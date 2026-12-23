function res = filter_mwf(varargin)
% FILTER_MWF 第4章 4.5节 多级维纳滤波器（MWF，完全免求逆实现）
% 支持两种调用模式，严格对应第4章PPT算法4.2与算法4.3:
%   模式1 (算法4.3 基于观测数据，降秩/满秩通用):
%     res = filter_mwf('data', u_in, d_in, M, D)
%     其中 u_in (1 x N) 为输入信号, d_in (1 x N) 为期望信号, M 为抽头数, D <= M 为分解级数
%   模式2 (算法4.2 基于已知统计特性 R0, p0, sigma2_d):
%     res = filter_mwf('stats', R0, p0, sigma2_d, D)
% 输出 res 包含:
%   e0      - 最终估计误差输出 e_0(n) = d_0(n) - d_hat_0(n) (模式1)
%   d_hat0  - 最终估计输出 d_hat_0(n) = conj(w_1) * e_1(n) (模式1)
%   w_stage - 各级标量权值 [w_1, ..., w_D]^T
%   delta   - 各级互相关范数 [delta_1, ..., delta_D]^T
%   xi      - 各级最小均方误差 [xi_1, ..., xi_D]^T
%   J_min   - 最终最小均方误差 (近似等于 sigma2_d - |delta_1|^2 / xi_1)
%   w_equiv - 等价的 M 维满阶/降秩横向滤波权向量 (便于与常规维纳对比)

    mode = lower(varargin{1});

    switch mode
        case 'data'
            u_in = varargin{2}(:).';
            d_in = varargin{3}(:).';
            M = varargin{4};
            N = numel(d_in);
            idx_v = M:N;
            L = numel(idx_v);
            if L < 1
                error('观测长度 N=%d 小于滤波器抽头数 M=%d。', N, M);
            end
            if numel(varargin) >= 5 && ~isempty(varargin{5})
                D = varargin{5};
            else
                D = M;
            end
            % 小样本秩亏保护：L 个快拍张成子空间维数至多为 min(M, L)，防止 D > L 放大舍入噪声
            D = min(max(1, D), min(M, L));

            % 构造输入向量矩阵 U_full (M x N)
            U_full = zeros(M, N);
            for k = 1:M
                U_full(k, k:N) = u_in(1 : N - k + 1);
            end

            % 取有效满抽头样本区间 n = M..N 进行统计量估计（与常规样本维纳同口径）
            U_curr = U_full(:, idx_v);
            d_curr = d_in(idx_v);

            % ---- 步骤 1: 前向递推计算互相关向量、阻塞矩阵与各级信号（算法4.3） ----
            delta = zeros(D, 1);
            sigma2_dm = zeros(D, 1);
            h_cell = cell(D, 1);
            B_cell = cell(D, 1);
            d_cell = cell(D, 1);
            d_full_cell = cell(D, 1);
            U_full_curr = U_full;

            D_eff = D;
            for m = 1:D
                p_prev = (U_curr * d_curr') / L; % 互相关向量估计 p_{m-1}
                delta(m) = norm(p_prev, 2);
                if m == 1 && delta(1) < 1e-14
                    % 首级零互相关退化保护：优雅返回零权向量，避免空单元访问崩溃
                    res.d_hat0 = zeros(1, N);
                    res.e0 = d_in;
                    res.w_stage = zeros(0, 1);
                    res.delta = zeros(0, 1);
                    res.xi = zeros(0, 1);
                    res.J_min = mean(abs(d_in(idx_v)).^2);
                    res.D_eff = 0;
                    res.w_equiv = zeros(M, 1);
                    return;
                end
                if m > 1 && delta(m) < 1e-10 * delta(1)
                    % 相对门限早停：残余互相关已归零或进入舍入噪声区
                    D_eff = m - 1;
                    break;
                end
                h_m = p_prev / delta(m);
                d_m = h_m' * U_curr;
                sigma2_dm(m) = real(d_m * d_m') / L;
                if m == 1 && sigma2_dm(1) < 1e-14
                    res.d_hat0 = zeros(1, N);
                    res.e0 = d_in;
                    res.w_stage = zeros(0, 1);
                    res.delta = zeros(0, 1);
                    res.xi = zeros(0, 1);
                    res.J_min = mean(abs(d_in(idx_v)).^2);
                    res.D_eff = 0;
                    res.w_equiv = zeros(M, 1);
                    return;
                end
                if m > 1 && sigma2_dm(m) < 1e-10 * sigma2_dm(1)
                    % 相对能量早停：防止秩亏方向进入后向递推导致权值爆炸
                    D_eff = m - 1;
                    break;
                end

                h_cell{m} = h_m;
                d_cell{m} = d_m;
                d_full_cell{m} = h_m' * U_full_curr;

                % 若还未到达最后一级，构造正交阻塞矩阵 B_m (满足 B_m * h_m = 0)
                if m < D && size(U_curr, 1) > 1
                    B_m = null(h_m')'; % (M-m) x (M-m+1)
                    B_cell{m} = B_m;
                    U_curr = B_m * U_curr;
                    U_full_curr = B_m * U_full_curr;
                    d_curr = d_m;
                end
            end

            D = D_eff;
            delta = delta(1:D);
            sigma2_dm = sigma2_dm(1:D);

            % ---- 步骤 2: 后向递推计算各级标量权值与估计误差（算法4.3） ----
            xi = zeros(D, 1);
            w_stage = zeros(D, 1);
            xi_floor = max(1e-14, 1e-12 * sigma2_dm(1));

            % 第 D 级初始化
            xi(D) = max(sigma2_dm(D), xi_floor);
            w_stage(D) = delta(D) / xi(D);
            e_next_full = d_full_cell{D};

            % m = D-1 递推回 1
            for m = (D - 1):-1:1
                xi(m) = max(sigma2_dm(m) - conj(w_stage(m + 1)) * delta(m + 1), xi_floor);
                w_stage(m) = delta(m) / xi(m);
                e_next_full = d_full_cell{m} - conj(w_stage(m + 1)) * e_next_full;
            end

            % 最终输出（全长 1 x N，及有效区间统计 MMSE）
            d_hat0 = conj(w_stage(1)) * e_next_full;
            e0 = d_in - d_hat0;
            J_min = mean(abs(e0(idx_v)).^2);

            % 顺带还原等价的 M 维滤波权向量 w_equiv（用于对照分析，不参与核心递推）
            w_equiv = reconstruct_equiv_weight(h_cell, B_cell, w_stage, D);

            res.d_hat0 = d_hat0;
            res.e0 = e0;
            res.w_stage = w_stage;
            res.delta = delta;
            res.xi = xi;
            res.J_min = J_min;
            res.D_eff = D;
            res.w_equiv = w_equiv;

        case 'stats'
            % 算法4.2（基于已知统计特性 R0, p0, sigma2_d）
            R_curr = varargin{2};
            p_curr = varargin{3}(:);
            sigma2_d0 = varargin{4};
            M = size(R_curr, 1);
            if numel(varargin) >= 5 && ~isempty(varargin{5})
                D = varargin{5};
            else
                D = M;
            end
            D = min(max(1, D), M);

            delta = zeros(D, 1);
            sigma2_dm = zeros(D, 1);
            h_cell = cell(D, 1);
            B_cell = cell(D, 1);

            D_eff = D;
            for m = 1:D
                delta(m) = norm(p_curr, 2);
                if m == 1 && delta(1) < 1e-14
                    % 首级零互相关退化保护
                    res.w_stage = zeros(0, 1);
                    res.delta = zeros(0, 1);
                    res.xi = zeros(0, 1);
                    res.J_min = real(sigma2_d0);
                    res.D_eff = 0;
                    res.w_equiv = zeros(M, 1);
                    return;
                end
                if m > 1 && delta(m) < 1e-10 * delta(1)
                    D_eff = m - 1;
                    break;
                end
                h_m = p_curr / delta(m);
                sigma2_dm(m) = real(h_m' * R_curr * h_m);
                if m == 1 && sigma2_dm(1) < 1e-14
                    res.w_stage = zeros(0, 1);
                    res.delta = zeros(0, 1);
                    res.xi = zeros(0, 1);
                    res.J_min = real(sigma2_d0);
                    res.D_eff = 0;
                    res.w_equiv = zeros(M, 1);
                    return;
                end
                if m > 1 && sigma2_dm(m) < 1e-10 * sigma2_dm(1)
                    D_eff = m - 1;
                    break;
                end

                h_cell{m} = h_m;
                if m < D && size(R_curr, 1) > 1
                    B_m = null(h_m')';
                    B_cell{m} = B_m;
                    p_curr = B_m * R_curr * h_m;
                    R_curr = B_m * R_curr * B_m';
                end
            end

            D = D_eff;
            delta = delta(1:D);
            sigma2_dm = sigma2_dm(1:D);

            xi = zeros(D, 1);
            w_stage = zeros(D, 1);
            xi_floor = max(1e-14, 1e-12 * sigma2_dm(1));
            xi(D) = max(sigma2_dm(D), xi_floor);
            w_stage(D) = delta(D) / xi(D);
            for m = (D - 1):-1:1
                xi(m) = max(sigma2_dm(m) - conj(w_stage(m + 1)) * delta(m + 1), xi_floor);
                w_stage(m) = delta(m) / xi(m);
            end

            J_min = real(sigma2_d0 - conj(w_stage(1)) * delta(1));
            w_equiv = reconstruct_equiv_weight(h_cell, B_cell, w_stage, D);

            res.w_stage = w_stage;
            res.delta = delta;
            res.xi = xi;
            res.J_min = J_min;
            res.D_eff = D;
            res.w_equiv = w_equiv;

        otherwise
            error('未知模式: %s，请使用 ''data'' 或 ''stats''。', mode);
    end
end

function w_eq = reconstruct_equiv_weight(h_cell, B_cell, w_stage, D)
    % 将各级标量权值回代为等价 M 维向量，便于和常规维纳权向量直接验证一致性
    M = numel(h_cell{1});
    w_eq = zeros(M, 1);
    B_prod = eye(M);
    sign_prod = 1;
    for m = 1:D
        % 第 m 级合成系数: (-1)^(m-1) * prod_{k=1}^m w_k
        sign_prod = sign_prod * w_stage(m);
        if m > 1
            sign_prod = -sign_prod;
        end
        g_m = B_prod' * h_cell{m};
        w_eq = w_eq + sign_prod * g_m;
        if m < D
            B_prod = B_cell{m} * B_prod;
        end
    end
end
