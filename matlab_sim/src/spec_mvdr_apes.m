function out = spec_mvdr_apes(x, M, fs, nfft, fb_avg)
% SPEC_MVDR_APES 第3章 3.4节 MVDR（算法3.6）与 3.5节 APES（算法3.7）纯手写实现
% 严格遵循PPT P98 与 P108-P114 公式:
%   x(n) = [x(n), x(n-1), ..., x(n-M+1)]^T, n = M-1..N-1, L = N - M + 1
%   a(w) = [1, exp(-jw), ..., exp(-j(M-1)w)]^T
%   R_hat = (1/L) * sum x(n) x(n)^H
%   g(w)  = (1/L) * sum x(n) exp(-jwn)
%   Q_hat(w) = R_f - g(w) g(w)^H
%   MVDR 谱: P_mvdr(w) = 1 / (a^H R_hat^-1 a)
%   APES 复幅度: alpha_hat(w) = (a^H Q_hat^-1 g) / (a^H Q_hat^-1 a)
% 注：
%   1) 利用 Sherman-Morrison 恒等式精确化简 alpha_apes(w)，数学等价且避免高 SNR 下除零放大。
%   2) APES（算法3.7）严格对应讲义前向公式 Q_hat(w) = R_f - g_f(w) g_f(w)^H；
%      当 fb_avg=true 时，MVDR 可使用前后向平均相关矩阵 R_hat 降低方差，而 APES 独立使用
%      前向相关矩阵 R_f 以与前向傅里叶向量 g_f(w) 严格配对，保证 Q_hat(w) 恒半正定。

    if nargin < 5 || isempty(fb_avg), fb_avg = false; end

    x = x(:).';
    N = numel(x);
    L = N - M + 1;
    if L < 2
        error('观测长度 N=%d 太短，不足以构造 M=%d 维样本矩阵。', N, M);
    end

    % 1. 构造观测矩阵 X (M x L) 与前向样本相关矩阵 R_f
    X = zeros(M, L);
    for l = 1:L
        n_idx = M + l - 1; % 对应 0-based 的 n = M-1 .. N-1
        X(:, l) = x(n_idx : -1 : n_idx - M + 1).';
    end

    R_f = (X * X') / L;
    R_f = 0.5 * (R_f + R_f');
    if fb_avg
        % 可选前后向平均（仅用于 MVDR，改善短样本估计方差）
        J = fliplr(eye(M));
        R_hat = 0.5 * (R_f + J * conj(R_f) * J);
        R_hat = 0.5 * (R_hat + R_hat');
    else
        R_hat = R_f;
    end

    % 微弱对角保护防止数值奇异
    reg_mvdr = 1e-10 * max(real(trace(R_hat)) / M, 1e-15);
    R_mvdr_reg = R_hat + reg_mvdr * eye(M);

    % 2. 构造频率轴与导向向量矩阵
    f_hz = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    omega = 2 * pi * f_hz / fs; % [-pi, pi)
    m_vec = (0:(M - 1)).';
    A = exp(-1j * (m_vec * omega)); % M x nfft

    % 3. MVDR 功率谱（算法3.6）
    RinvA = R_mvdr_reg \ A; % M x nfft
    denom_mvdr = real(sum(conj(A) .* RinvA, 1));
    P_mvdr = 1 ./ max(denom_mvdr, 1e-15);

    % 4. 用 FFT 高效精确计算全部频率点上的前向 g(w) = (1/L) * sum_{n=M-1}^{N-1} x(n) e^{-jwn}
    % 对 X 的每一行做 nfft 点 FFT，再乘以起始相位偏移 exp(-j*w*(M-1))
    G_raw = fftshift(fft(X, nfft, 2), 2) / L; % 对应 l=0..L-1
    phase_shift = exp(-1j * omega * (M - 1));
    G = G_raw .* phase_shift; % M x nfft

    % MVDR 复幅度估计（方便与 APES 幅度对比：Capon 复幅度 = (a^H R_hat^-1 g)/(a^H R_hat^-1 a)）
    RinvG_mvdr = R_mvdr_reg \ G;
    aRinvG_mvdr = sum(conj(A) .* RinvG_mvdr, 1);
    alpha_mvdr = aRinvG_mvdr ./ max(denom_mvdr, 1e-15);
    amp_mvdr = abs(alpha_mvdr);

    % 5. 利用矩阵求逆引理精确计算 APES 复幅度估计 alpha_hat(w)（算法3.7，严格基于前向 R_f）
    % 设 u = R_f^-1 * g, v = R_f^-1 * a:
    %   Q_hat^-1 = R_f^-1 + (u * u^H) / (1 - g^H * u)
    %   a^H Q_hat^-1 g = (a^H u) / (1 - g^H u)
    %   a^H Q_hat^-1 a = (a^H v) + |a^H u|^2 / (1 - g^H u)
    % 分子分母同乘 one_minus = 1 - g^H u，消去高 SNR 下的除零放大:
    %   alpha_apes = (a^H u) / ((1 - g^H u) * (a^H v) + |a^H u|^2)
    if fb_avg
        reg_f = 1e-10 * max(real(trace(R_f)) / M, 1e-15);
        R_f_reg = R_f + reg_f * eye(M);
        RinvA_f = R_f_reg \ A;
        RinvG_f = R_f_reg \ G;
        aRinvA_f = real(sum(conj(A) .* RinvA_f, 1));
        aRinvG_f = sum(conj(A) .* RinvG_f, 1);
    else
        RinvG_f = RinvG_mvdr;
        aRinvA_f = denom_mvdr;
        aRinvG_f = aRinvG_mvdr;
    end

    gRinvG_f = real(sum(conj(G) .* RinvG_f, 1)); % 1 x nfft，由柯西-施瓦茨恒 <= 1
    one_minus = max(1 - gRinvG_f, 1e-12);
    alpha_apes = aRinvG_f ./ max(one_minus .* aRinvA_f + abs(aRinvG_f).^2, 1e-15);
    amp_apes = abs(alpha_apes);

    out.f_hz = f_hz;
    out.P_mvdr = P_mvdr;
    out.alpha_apes = alpha_apes;
    out.amp_apes = amp_apes;
    out.alpha_mvdr = alpha_mvdr;
    out.amp_mvdr = amp_mvdr;
    out.R_hat = R_hat;
end
