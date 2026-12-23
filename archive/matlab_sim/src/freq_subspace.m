function out = freq_subspace(x, M, K, fs, nfft, fb_avg)
% FREQ_SUBSPACE 第3章 3.6节 MUSIC（算法3.8）、Root-MUSIC（算法3.9）、ESPRIT（算法3.11）
% 全部严格按课程PPT公式纯手写实现
% 输入:
%   x      - 观测信号 (1 x N)
%   M      - 相关矩阵维数 (需满足 M > K)
%   K      - 信号源个数（可由 est_source_num 的 AIC/MDL 提供）
%   fs     - 采样率 (Hz)
%   nfft   - MUSIC 伪谱扫描网格点数
%   fb_avg - 是否启用前后向平滑（默认 false，严格对应讲义基础公式）
% 输出 out 包含:
%   f_hz           - 频率轴 [-fs/2, fs/2) (Hz)
%   P_music        - MUSIC 伪谱 (1 x nfft)
%   f_music_hz     - MUSIC 谱峰搜索得到的 K 个频率估计 (Hz)
%   f_rootmusic_hz - Root-MUSIC 多项式求根得到的 K 个频率估计 (Hz)
%   f_esprit_hz    - ESPRIT 广义特征分解得到的 K 个频率估计 (Hz)
%   roots_all      - Root-MUSIC 全部多项式根（便于调试分析）
%   R_hat          - 样本相关矩阵 (M x M)
%   eigvals        - 降序排列的特征值 (M x 1)

    if nargin < 6 || isempty(fb_avg), fb_avg = false; end

    x = x(:).';
    N = numel(x);
    L = N - M + 1;

    % 1. 构造样本相关矩阵 R_hat (M x M)
    X = zeros(M, L);
    for l = 1:L
        n_idx = M + l - 1;
        X(:, l) = x(n_idx : -1 : n_idx - M + 1).';
    end
    R_hat = (X * X') / L;
    if fb_avg
        J = fliplr(eye(M));
        R_hat = 0.5 * (R_hat + J * conj(R_hat) * J);
    end
    R_hat = 0.5 * (R_hat + R_hat'); % 保证精确 Hermite 对称

    % 2. 特征分解，划分信号子空间 Us (M x K) 与噪声子空间 G (M x (M-K))
    [V, D_mat] = eig(R_hat);
    [eigvals, idx_sort] = sort(real(diag(D_mat)), 'descend');
    V = V(:, idx_sort);
    K_eff = min(max(1, K), M - 1);
    Us = V(:, 1 : K_eff);      % 信号子空间特征向量矩阵
    G  = V(:, K_eff + 1 : end); % 噪声子空间特征向量矩阵
    C_noise = G * G';

    % 3. MUSIC 伪谱（算法3.8）
    f_hz = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    omega = 2 * pi * f_hz / fs;
    m_vec = (0:(M - 1)).';
    A = exp(-1j * (m_vec * omega));
    denom = real(sum(conj(A) .* (C_noise * A), 1));
    P_music = 1 ./ max(denom, 1e-15);

    % 从 MUSIC 伪谱中提取前 K 个显著局部极大值频率
    f_music_hz = extract_top_k_peaks(P_music, f_hz, K_eff);

    % 4. Root-MUSIC（算法3.9，PPT P133-P136）
    % 方程 a^T(z^-1) * G * G^H * a(z) = sum_{l=-(M-1)}^{M-1} c_l * z^l = 0
    % 其中 c_l = sum_{p - q = l} C_noise(p, q)，因 C_noise 共轭对称，根成倒易共轭双生对 {r, 1/conj(r)} 出现
    % MATLAB roots 接收降幂系数 [c_{M-1}, c_{M-2}, ..., c_0, ..., c_{-(M-1)}]
    poly_coeffs = zeros(1, 2 * M - 1);
    for l = -(M - 1) : (M - 1)
        % diag(C_noise, -l) 的元素恰为满足 row - col = l 的矩阵元
        c_l = sum(diag(C_noise, -l));
        poly_coeffs(M - l) = c_l; % l = M-1 -> index 1; l = -(M-1) -> index 2M-1
    end
    r_all = roots(poly_coeffs);
    r_sel = select_rootmusic_roots(r_all, K_eff);
    f_rootmusic_hz = sort(angle(r_sel).' * fs / (2 * pi));

    % 5. ESPRIT（基于算法3.11旋转不变原理的信号子空间 TLS-ESPRIT，PPT P137-P145）
    % 原理说明：与讲义算法 3.11 在全空间求解近奇异矩阵束 (C_xx, C_xy)（易残留 M-K 个噪声伪根）等价，
    % 在已估计信号子空间 Us = A*T 中利用相邻 1 样点移位子阵的旋转不变关系：
    %   Us1 = Us(1:M-1, :) = A_1 * T,   Us2 = Us(2:M, :) = A_1 * Phi^{-1} * T = Us1 * Psi
    % 其中 Phi = diag(exp(j*omega_1), ..., exp(j*omega_K))，Psi = T^{-1} * Phi^{-1} * T。
    % 直接在 K 维信号子空间求解全最小二乘（TLS-ESPRIT）可彻底消除 M-K 个噪声伪根，
    % 且因 Us 直接来自 R_hat，天然与前后向平滑选项 fb_avg 保持一致。
    Us1 = Us(1 : M - 1, :);
    Us2 = Us(2 : M, :);
    [~, ~, V_tls] = svd([Us1, Us2]); % V_tls 为 (2*K_eff) x (2*K_eff)
    V12 = V_tls(1 : K_eff,         K_eff + 1 : 2 * K_eff);
    V22 = V_tls(K_eff + 1 : 2 * K_eff, K_eff + 1 : 2 * K_eff);
    if rcond(V22) > 1e-10
        Psi = -V12 / V22;
    else
        % 极端病态回退至 LS-ESPRIT
        Psi = Us1 \ Us2;
    end
    lam_sel = eig(Psi);
    % Psi 特征值为 exp(-j*omega_k)，故频率为 -angle(lam_sel) * fs / (2*pi)
    f_esprit_hz = sort(-angle(lam_sel).' * fs / (2 * pi));

    out.f_hz = f_hz;
    out.P_music = P_music;
    out.f_music_hz = sort(f_music_hz);
    out.f_rootmusic_hz = f_rootmusic_hz;
    out.f_esprit_hz = f_esprit_hz;
    out.roots_all = r_all;
    out.R_hat = R_hat;
    out.eigvals = eigvals;
end

function r_sel = select_rootmusic_roots(r_all, K_eff)
% SELECT_ROOTMUSIC_ROOTS 优先选取单位圆内根并按倒易共轭双生根对 {r, 1/conj(r)} 去重
% 彻底杜绝高 SNR/无噪场景下同一频率的圆内/圆外双生根被重复选中而丢频的问题
    r_valid = r_all(isfinite(r_all) & abs(r_all) > 1e-12);
    if isempty(r_valid)
        r_sel = ones(K_eff, 1);
        return;
    end

    % 按距单位圆距离升序排列（同距离优先单位圆内根）
    [~, ord] = sortrows([abs(1 - abs(r_valid)), abs(r_valid)], [1, 2]);
    r_sorted = r_valid(ord);
    n_r = numel(r_sorted);
    used = false(n_r, 1);

    r_in_unique = complex(zeros(0, 1));
    r_all_unique = complex(zeros(0, 1));

    for ii = 1:n_r
        if used(ii), continue; end
        used(ii) = true;
        r_curr = r_sorted(ii);
        r_recip = 1 / conj(r_curr);
        r_keep = r_curr;

        % 在剩余未使用根中匹配倒易共轭双生根 1/conj(r_curr)
        avail = find(~used);
        if ~isempty(avail)
            dists = abs(r_sorted(avail) - r_recip);
            [min_d, idx_min] = min(dists);
            tol_pair = 1e-3 * max(1, abs(r_recip));
            if min_d <= tol_pair
                jj = avail(idx_min);
                used(jj) = true;
                % 成对双生根优先保留单位圆内（模长更小）的一支
                if abs(r_sorted(jj)) < abs(r_curr)
                    r_keep = r_sorted(jj);
                end
            end
        end

        r_all_unique(end + 1, 1) = r_keep; %#ok<AGROW>
        if abs(r_keep) <= 1 + 1e-5
            r_in_unique(end + 1, 1) = r_keep; %#ok<AGROW>
        end
    end

    if numel(r_in_unique) >= K_eff
        pool = r_in_unique;
    else
        pool = r_all_unique;
    end
    [~, idx_p] = sort(abs(1 - abs(pool)), 'ascend');
    n_pick = min(K_eff, numel(pool));
    r_sel = pool(idx_p(1:n_pick));
    if n_pick < K_eff
        r_sel = [r_sel; ones(K_eff - n_pick, 1)];
    end
end

function f_peaks = extract_top_k_peaks(P, f_hz, K)
% EXTRACT_TOP_K_PEAKS 提取 MUSIC 伪谱前 K 个显著局部极大值
% 当双峰合并导致局部极大值不足 K 个时，保留全部已检出的局部极大值，
% 并对剩余名额施加最小频间距非极大值抑制，避免全部堆叠在同一主峰相邻栅格上
    nfft = numel(P);
    % 周期边界局部极大值检测
    P_prev = [P(end), P(1:end-1)];
    P_next = [P(2:end), P(1)];
    is_pk = (P > P_prev) & (P >= P_next);
    pk_idx = find(is_pk);

    if numel(pk_idx) >= K
        [~, ord] = sort(P(pk_idx), 'descend');
        sel_idx = pk_idx(ord(1:K));
        f_peaks = f_hz(sel_idx);
        return;
    end

    % 保留已检出的全部局部极大值（按谱值降序）
    if ~isempty(pk_idx)
        [~, ord] = sort(P(pk_idx), 'descend');
        sel_idx = pk_idx(ord);
    else
        sel_idx = zeros(1, 0);
    end

    % 剩余名额采用循环距离非极大值抑制，避免堆在同一主峰的相邻栅格点
    min_sep = max(2, round(nfft / 128));
    [~, global_ord] = sort(P, 'descend');
    while numel(sel_idx) < K
        added_any = false;
        for ii = 1:nfft
            cand = global_ord(ii);
            if isempty(sel_idx)
                is_far = true;
            else
                d_lin = abs(cand - sel_idx);
                d_circ = min(d_lin, nfft - d_lin);
                is_far = all(d_circ >= min_sep);
            end
            if is_far
                sel_idx(end + 1) = cand; %#ok<AGROW>
                added_any = true;
                if numel(sel_idx) == K
                    break;
                end
            end
        end
        if ~added_any
            min_sep = max(1, floor(min_sep / 2));
            if min_sep == 1 && numel(sel_idx) < K
                rem_idx = setdiff(global_ord, sel_idx, 'stable');
                need = K - numel(sel_idx);
                sel_idx = [sel_idx, rem_idx(1:need)]; %#ok<AGROW>
                break;
            end
        end
    end

    f_peaks = f_hz(sel_idx(1:K));
end
