function [rmse_hz, crlb_var_hz] = calc_error_bound(freqs_hz, amps, phases, sigma2_v, N, fs)
% CALC_ERROR_BOUND 复高斯白噪声下多正弦频率估计的理论最优误差下界（CRLB，文献补充基准）
% 参考: S. M. Kay, Fundamentals of Statistical Signal Processing: Estimation Theory (1993)
%       P. Stoica & A. Nehorai, IEEE Trans. ASSP (1989)
% 说明: 精确构造含未知频率、幅度、相位的 Fisher 信息矩阵，考虑近邻频率间的耦合效应。
% 输入:
%   freqs_hz - 各频率分量真值 (1 x K, Hz)
%   amps     - 各分量真实幅度 (1 x K)
%   phases   - 各分量真实相位 (1 x K, rad)
%   sigma2_v - 复高斯白噪声总方差 E{|v(n)|^2}
%   N        - 观测样本点数
%   fs       - 采样率 (Hz)
% 输出:
%   rmse_hz     - 各频率分量的理论最优均方根误差下界 (1 x K, Hz)
%   crlb_var_hz - 各频率分量的理论方差下界 (1 x K, Hz^2)

    K = numel(freqs_hz);
    n = (0:(N - 1)).';
    omega = 2 * pi * freqs_hz / fs;

    % 构造复信号关于实参数向量 theta = [omega_1..K, A_1..K, phi_1..K]^T 的雅可比矩阵 J (N x 3K)
    J = zeros(N, 3 * K);
    for k = 1:K
        e_k = exp(1j * (omega(k) * n + phases(k)));
        J(:, k)         = 1j * amps(k) * n .* e_k; % ds / d(omega_k)
        J(:, K + k)     = e_k;                     % ds / d(A_k)
        J(:, 2 * K + k) = 1j * amps(k) * e_k;      % ds / d(phi_k)
    end

    % 复高斯白噪声下 Fisher 信息矩阵: FIM = (2 / sigma2_v) * Re(J^H * J)
    FIM = (2 / sigma2_v) * real(J' * J);
    cov_bound = FIM \ eye(3 * K);

    var_omega = diag(cov_bound(1:K, 1:K)).';
    crlb_var_hz = var_omega * (fs / (2 * pi))^2;
    rmse_hz = sqrt(max(crlb_var_hz, 0));
end
