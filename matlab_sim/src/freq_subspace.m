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

    % 2. 特征分解，划分信号子空间与噪声子空间 G (M x (M-K))
    [V, D_mat] = eig(R_hat);
    [eigvals, idx_sort] = sort(real(diag(D_mat)), 'descend');
    V = V(:, idx_sort);
    K_eff = min(max(1, K), M - 1);
    G = V(:, K_eff + 1 : end); % 噪声子空间特征向量矩阵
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
    % 其中 c_l = sum_{p - q = l} C_noise(p, q)
    % MATLAB roots 接收降幂系数 [c_{M-1}, c_{M-2}, ..., c_0, ..., c_{-(M-1)}]
    poly_coeffs = zeros(1, 2 * M - 1);
    for l = -(M - 1) : (M - 1)
        % diag(C_noise, -l) 的元素恰为满足 row - col = l 的矩阵元
        c_l = sum(diag(C_noise, -l));
        poly_coeffs(M - l) = c_l; % l = M-1 -> index 1; l = -(M-1) -> index 2M-1
    end
    r_all = roots(poly_coeffs);
    % 选取单位圆内 (|z| <= 1 + 1e-9) 最接近单位圆的 K 个根
    r_in = r_all(abs(r_all) <= 1 + 1e-7);
    if numel(r_in) < K_eff
        r_in = r_all;
    end
    [~, idx_r] = sort(abs(1 - abs(r_in)), 'ascend');
    r_sel = r_in(idx_r(1:K_eff));
    f_rootmusic_hz = sort(angle(r_sel).' * fs / (2 * pi));

    % 5. ESPRIT（算法3.11，PPT P137-P145）
    % x(n) = [x(n),...,x(n-M+1)]^T, y(n) = x(n+1) = [x(n+1),...,x(n-M+2)]^T
    L_es = N - M;
    X_es = X(:, 1:L_es);
    Y_es = X(:, 2:L_es + 1);
    R_xx = (X_es * X_es') / L_es;
    R_xy = (X_es * Y_es') / L_es;
    R_xx = 0.5 * (R_xx + R_xx');

    % 噪声方差估计 lambda_min（PPT 算法3.11 步骤2）
    eig_xx = sort(real(eig(R_xx)), 'ascend');
    % 若 M-K > 1，取最小特征值（或噪声子空间均值，此处严格按算法3.11取最小特征值）
    lambda_min = max(eig_xx(1), 0);

    % 构造去噪矩阵对 C_xx, C_xy（PPT 算法3.11 步骤3）
    Z_shift = diag(ones(M - 1, 1), 1);
    C_xx = R_xx - lambda_min * eye(M);
    C_xy = R_xy - lambda_min * Z_shift;

    % 广义特征分解 C_xx * u = lambda * C_xy * u，最接近单位圆的 K 个特征值相位为频率估计
    geigs = eig(C_xx, C_xy);
    valid_mask = isfinite(geigs) & (abs(geigs) > 0.2) & (abs(geigs) < 5.0);
    geigs_v = geigs(valid_mask);

    if numel(geigs_v) >= K_eff
        [~, idx_g] = sort(abs(abs(geigs_v) - 1), 'ascend');
        lam_sel = geigs_v(idx_g(1:K_eff));
        f_esprit_hz = sort(angle(lam_sel).' * fs / (2 * pi));
    else
        % 极端低信噪比广义特征分解奇异时，回退至信号子空间旋转不变估计保证不中断
        Us = V(:, 1:K_eff);
        Us1 = Us(1:M-1, :);
        Us2 = Us(2:M, :);
        Psi = Us1 \ Us2;
        lam_sel = eig(Psi);
        f_esprit_hz = sort(-angle(lam_sel).' * fs / (2 * pi));
    end

    out.f_hz = f_hz;
    out.P_music = P_music;
    out.f_music_hz = sort(f_music_hz);
    out.f_rootmusic_hz = f_rootmusic_hz;
    out.f_esprit_hz = f_esprit_hz;
    out.roots_all = r_all;
    out.R_hat = R_hat;
    out.eigvals = eigvals;
end

function f_peaks = extract_top_k_peaks(P, f_hz, K)
    nfft = numel(P);
    % 周期边界局部极大值检测
    P_prev = [P(end), P(1:end-1)];
    P_next = [P(2:end), P(1)];
    is_pk = (P > P_prev) & (P >= P_next);
    pk_idx = find(is_pk);
    if numel(pk_idx) < K
        [~, s_idx] = sort(P, 'descend');
        f_peaks = f_hz(s_idx(1:K));
        return;
    end
    [~, ord] = sort(P(pk_idx), 'descend');
    sel_idx = pk_idx(ord(1:K));
    f_peaks = f_hz(sel_idx);
end
