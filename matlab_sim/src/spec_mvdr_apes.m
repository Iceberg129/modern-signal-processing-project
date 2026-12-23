function out = spec_mvdr_apes(x, M, fs, nfft, fb_avg)
% SPEC_MVDR_APES 第3章 3.4节 MVDR（算法3.6）与 3.5节 APES（算法3.7）纯手写实现
% 严格遵循PPT P98 与 P108-P114 公式:
%   x(n) = [x(n), x(n-1), ..., x(n-M+1)]^T, n = M-1..N-1, L = N - M + 1
%   a(w) = [1, exp(-jw), ..., exp(-j(M-1)w)]^T
%   R_hat = (1/L) * sum x(n) x(n)^H
%   g(w)  = (1/L) * sum x(n) exp(-jwn)
%   Q_hat(w) = R_hat - g(w) g(w)^H
%   MVDR 谱: P_mvdr(w) = 1 / (a^H R_hat^-1 a)
%   APES 复幅度: alpha_hat(w) = (a^H Q_hat^-1 g) / (a^H Q_hat^-1 a)
% 注：利用 Sherman-Morrison 恒等式精确求 Q_hat^-1(w)，数学等价且提速百倍。

    if nargin < 5 || isempty(fb_avg), fb_avg = false; end

    x = x(:).';
    N = numel(x);
    L = N - M + 1;
    if L < 2
        error('观测长度 N=%d 太短，不足以构造 M=%d 维样本矩阵。', N, M);
    end

    % 1. 构造观测矩阵 X (M x L)
    X = zeros(M, L);
    for l = 1:L
        n_idx = M + l - 1; % 对应 0-based 的 n = M-1 .. N-1
        X(:, l) = x(n_idx : -1 : n_idx - M + 1).';
    end

    R_hat = (X * X') / L;
    if fb_avg
        % 可选前后向平均，改善短样本估计方差
        J = fliplr(eye(M));
        R_hat = 0.5 * (R_hat + J * conj(R_hat) * J);
    end

    % 微弱对角保护防止数值奇异
    reg = 1e-10 * real(trace(R_hat)) / M;
    R_inv = inv(R_hat + reg * eye(M));

    % 2. 构造频率轴与导向向量矩阵
    f_hz = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    omega = 2 * pi * f_hz / fs; % [-pi, pi)
    m_vec = (0:(M - 1)).';
    A = exp(-1j * (m_vec * omega)); % M x nfft

    % 3. MVDR 功率谱（算法3.6）
    RinvA = R_inv * A; % M x nfft
    denom_mvdr = real(sum(conj(A) .* RinvA, 1));
    P_mvdr = 1 ./ max(denom_mvdr, 1e-15);
    % MVDR 幅度谱估计（方便与 APES 幅度对比：Capon 复幅度 = (a^H R^-1 g)/(a^H R^-1 a)）

    % 4. 用 FFT 高效精确计算全部频率点上的 g(w) = (1/L) * sum_{n=M-1}^{N-1} x(n) e^{-jwn}
    % 对 X 的每一行做 nfft 点 FFT，再乘以起始相位偏移 exp(-j*w*(M-1))
    G_raw = fftshift(fft(X, nfft, 2), 2) / L; % 对应 l=0..L-1
    phase_shift = exp(-1j * omega * (M - 1));
    G = G_raw .* phase_shift; % M x nfft

    % 5. 利用矩阵求逆引理精确计算 APES 复幅度估计 alpha_hat(w)（算法3.7）
    % 设 u = R^-1 * g, v = R^-1 * a:
    %   Q^-1 = R^-1 + (u * u^H) / (1 - g^H * u)
    %   a^H Q^-1 g = (a^H u) / (1 - g^H u)
    %   a^H Q^-1 a = (a^H v) + |a^H u|^2 / (1 - g^H u)
    RinvG = R_inv * G;                         % M x nfft
    gRinvG = real(sum(conj(G) .* RinvG, 1));   % 1 x nfft
    aRinvG = sum(conj(A) .* RinvG, 1);         % 1 x nfft
    aRinvA = denom_mvdr;                       % 1 x nfft

    one_minus = max(1 - gRinvG, 1e-12);
    num_apes = aRinvG ./ one_minus;
    den_apes = aRinvA + (abs(aRinvG).^2) ./ one_minus;

    alpha_apes = num_apes ./ max(den_apes, 1e-15);
    amp_apes = abs(alpha_apes);

    % 同步输出 MVDR 复幅度估计（用于对比二者幅度偏差）
    alpha_mvdr = aRinvG ./ max(aRinvA, 1e-15);
    amp_mvdr = abs(alpha_mvdr);

    out.f_hz = f_hz;
    out.P_mvdr = P_mvdr;
    out.alpha_apes = alpha_apes;
    out.amp_apes = amp_apes;
    out.alpha_mvdr = alpha_mvdr;
    out.amp_mvdr = amp_mvdr;
    out.R_hat = R_hat;
end
