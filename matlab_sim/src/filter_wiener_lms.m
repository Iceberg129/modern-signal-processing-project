function res = filter_wiener_lms(u_in, d_in, M, method, params)
% FILTER_WIENER_LMS 第4章 维纳滤波、SD、LMS、NLMS、变步长LMS、泄漏LMS及线性预测白化（纯手写）
% 严格遵循第4章PPT符号:
%   u(n) = [u(n), u(n-1), ..., u(n-M+1)]^T
%   d_hat(n) = w^H * u(n),  e(n) = d(n) - d_hat(n)
% 输入:
%   u_in   - 滤波器输入序列 u(n) (1 x N)；当 method='lp_whiten' 时 u_in 与 d_in 均为单路观测序列
%   d_in   - 期望响应序列 d(n) (1 x N)
%   M      - 横向滤波器抽头数（对于 lp_whiten 为线性预测阶数 p）
%   method - 'wiener' | 'sd' | 'lms' | 'nlms' | 'vss_lms' | 'leaky_lms' | 'lp_whiten'
%   params - 算法参数结构体
% 输出 res 包含:
%   y      - 滤波器估计输出 d_hat(n) (1 x N)
%   e      - 估计误差输出 e(n) = d(n) - d_hat(n) (1 x N，干扰对消场景下即为抑制后目标信号)
%   w      - 最终权向量 (M x 1)
%   w_hist - 权向量迭代历史 (M x N，迭代类算法统一记录第 n 步更新后的权向量 w(n+1))
%   mse    - 瞬时平方误差 |e(n)|^2 (1 x N)

    if nargin < 5, params = struct(); end
    u = u_in(:).';
    d = d_in(:).';
    N = numel(d);

    % 构造数据快照矩阵 U (M x N)，第 n 列为 [u(n), u(n-1), ..., u(n-M+1)]^T (因果零填充)
    U = zeros(M, N);
    for k = 1:M
        U(k, k:N) = u(1 : N - k + 1);
    end

    switch lower(method)
        case 'wiener'
            % 4.2.2节 维纳-霍夫方程 R * w_o = p
            idx_valid = M:N;
            L = numel(idx_valid);
            U_v = U(:, idx_valid);
            d_v = d(idx_valid);
            R_hat = (U_v * U_v') / L;
            p_hat = (U_v * d_v') / L;
            % 为防止极小样本时矩阵奇异报错，仅在条件数极差时使用极微弱数值保护
            reg = 0;
            if isfield(params, 'reg'), reg = params.reg; end
            w = (R_hat + reg * eye(M)) \ p_hat;
            y = w' * U;
            e = d - y;
            w_hist = repmat(w, 1, N);

        case 'sd'
            % 4.3.1节 最陡下降法 w(n+1) = w(n) + mu * (p - R * w(n))
            mu = params.mu;
            idx_valid = M:N;
            L = numel(idx_valid);
            R_hat = (U(:, idx_valid) * U(:, idx_valid)') / L;
            p_hat = (U(:, idx_valid) * d(idx_valid)') / L;
            w = zeros(M, 1);
            w_hist = zeros(M, N);
            y = zeros(1, N);
            e = zeros(1, N);
            for n = 1:N
                y(n) = w' * U(:, n);
                e(n) = d(n) - y(n);
                w = w + mu * (p_hat - R_hat * w);
                w_hist(:, n) = w;
            end

        case 'lms'
            % 4.4.1节 算法4.1 标准LMS: w(n+1) = w(n) + mu * u(n) * conj(e(n))
            mu = params.mu;
            w = zeros(M, 1);
            w_hist = zeros(M, N);
            y = zeros(1, N);
            e = zeros(1, N);
            for n = 1:N
                un = U(:, n);
                y(n) = w' * un;
                e(n) = d(n) - y(n);
                w = w + mu * un * conj(e(n));
                w_hist(:, n) = w;
            end

        case 'nlms'
            % 4.4.5节 归一化LMS: w(n+1) = w(n) + (mu_tilde / (||u(n)||^2 + eps)) * u(n) * conj(e(n))
            mu_tilde = params.mu;
            eps_val = 1e-6;
            if isfield(params, 'eps'), eps_val = params.eps; end
            w = zeros(M, 1);
            w_hist = zeros(M, N);
            y = zeros(1, N);
            e = zeros(1, N);
            for n = 1:N
                un = U(:, n);
                y(n) = w' * un;
                e(n) = d(n) - y(n);
                norm2 = real(un' * un);
                w = w + (mu_tilde / (norm2 + eps_val)) * un * conj(e(n));
                w_hist(:, n) = w;
            end

        case 'vss_lms'
            % 4.4.5节 变步长LMS: mu(n+1) = alpha * mu(n) + gamma * |e(n)|^2
            alpha = params.alpha;
            gamma_v = params.gamma;
            mu_max = params.mu_max;
            mu_min = params.mu_min;
            mu_n = mu_max;
            w = zeros(M, 1);
            w_hist = zeros(M, N);
            mu_hist = zeros(1, N);
            y = zeros(1, N);
            e = zeros(1, N);
            for n = 1:N
                un = U(:, n);
                y(n) = w' * un;
                e(n) = d(n) - y(n);
                w = w + mu_n * un * conj(e(n));
                mu_hist(n) = mu_n;
                mu_n = alpha * mu_n + gamma_v * abs(e(n))^2;
                mu_n = min(max(mu_n, mu_min), mu_max);
                w_hist(:, n) = w;
            end
            res.mu_hist = mu_hist;

        case 'leaky_lms'
            % 4.4.5节 泄漏LMS: w(n+1) = (1 - mu*alpha)*w(n) + mu*u(n)*conj(e(n))
            mu = params.mu;
            alpha = params.alpha;
            w = zeros(M, 1);
            w_hist = zeros(M, N);
            y = zeros(1, N);
            e = zeros(1, N);
            for n = 1:N
                un = U(:, n);
                y(n) = w' * un;
                e(n) = d(n) - y(n);
                w = (1 - mu * alpha) * w + mu * un * conj(e(n));
                w_hist(:, n) = w;
            end

        case 'lp_whiten'
            % 4.6节 线性预测器（白化滤波器）: 用过去 M 个样本预测当前样本 d(n)
            % 构造一步前向预测输入向量 u_lp(n) = [d(n-1), d(n-2), ..., d(n-M)]^T
            U_lp = zeros(M, N);
            for k = 1:M
                U_lp(k, k+1:N) = d(1 : N - k);
            end
            idx_valid = (M + 1):N;
            L = numel(idx_valid);
            R_lp = (U_lp(:, idx_valid) * U_lp(:, idx_valid)') / L;
            p_lp = (U_lp(:, idx_valid) * d(idx_valid)') / L;
            w = (R_lp + 1e-10 * trace(R_lp) / M * eye(M)) \ p_lp;
            y = w' * U_lp;
            e = d - y; % 预测误差即为白化后输出
            w_hist = repmat(w, 1, N);

        otherwise
            error('不支持的滤波方法: %s', method);
    end

    res.y = y;
    res.e = e;
    res.w = w;
    res.w_hist = w_hist;
    res.mse = abs(e).^2;
end
