function out = spec_classic_ar(x, fs, nfft, opts)
% SPEC_CLASSIC_AR 第3章 经典功率谱估计（周期图/BT/Welch）与 AR 参数模型谱估计（Levinson-Durbin）
% 全部严格按第3章PPT 3.1-3.2节（算法3.1、3.2、3.3）纯手写实现
% 输入:
%   x    - 观测序列 (1 x N)
%   fs   - 采样率 (Hz)
%   nfft - 频率网格点数
%   opts - 可选参数结构体: welch_win, welch_overlap, bt_M, ar_order
% 输出 out 包含:
%   f_hz      - 频率轴 [-fs/2, fs/2) (1 x nfft)
%   S_per     - 周期图功率谱 (1 x nfft)
%   S_bt      - BT 自相关法功率谱 (1 x nfft)
%   S_welch   - Welch 修正平均周期图功率谱 (1 x nfft)
%   S_ar      - AR(p) 参数模型功率谱 (1 x nfft)
%   ar_a      - AR 模型系数 [1, a_1, ..., a_p]
%   ar_sigma2 - AR 模型输入白噪声方差估计
%   r_biased  - 有偏自相关函数估计 r_hat(0..p)

    if nargin < 4, opts = struct(); end
    x = x(:).';
    N = numel(x);

    welch_win = min(32, N);
    if isfield(opts, 'welch_win'), welch_win = min(opts.welch_win, N); end
    welch_overlap = floor(welch_win / 2);
    if isfield(opts, 'welch_overlap'), welch_overlap = min(opts.welch_overlap, welch_win - 1); end
    bt_M = min(floor(N / 2), N - 1);
    if isfield(opts, 'bt_M'), bt_M = min(opts.bt_M, N - 1); end
    p = min(16, N - 2);
    if isfield(opts, 'ar_order'), p = min(opts.ar_order, N - 2); end

    % 双边中心化频率轴 [-fs/2, fs/2)
    f_hz = (-nfft/2 : nfft/2 - 1) * (fs / nfft);

    % ---- 1. 周期图法（3.1.2节） ----
    X_fft = fftshift(fft(x, nfft));
    S_per = (abs(X_fft).^2) / N;

    % ---- 2. BT 自相关法（3.1.1节，采用有偏自相关估计保证半正定性） ----
    r_full = zeros(1, 2 * bt_M + 1); % m = -bt_M .. bt_M
    for m = 0:bt_M
        % r_hat(m) = (1/N) * sum_{n=m}^{N-1} x(n) * conj(x(n-m))
        rm = sum(x(m + 1 : N) .* conj(x(1 : N - m))) / N;
        r_full(bt_M + 1 + m) = rm;
        if m > 0
            r_full(bt_M + 1 - m) = conj(rm);
        end
    end
    % 对延迟 m 加三角窗/矩形窗并计算傅里叶变换
    lags = -bt_M : bt_M;
    w_bt = 1 - abs(lags) / (bt_M + 1); % Bartlett 窗保证功率谱非负
    omega_grid = 2 * pi * f_hz / fs;
    E_bt = exp(-1j * (lags.' * omega_grid));
    S_bt = real((r_full .* w_bt) * E_bt);
    S_bt = max(S_bt, 1e-15);

    % ---- 3. Welch 修正平均周期图法（3.1.4节） ----
    step = welch_win - welch_overlap;
    L_seg = floor((N - welch_overlap) / step);
    if L_seg < 1
        L_seg = 1;
        welch_win = N;
        step = N;
    end
    k_w = 0:(welch_win - 1);
    win = 0.54 - 0.46 * cos(2 * pi * k_w / max(welch_win - 1, 1)); % 海明窗
    U_norm = sum(win.^2) / welch_win; % 归一化因子 U (PPT P25)

    S_welch = zeros(1, nfft);
    for seg = 1:L_seg
        idx_start = (seg - 1) * step + 1;
        x_seg = x(idx_start : idx_start + welch_win - 1) .* win;
        X_seg = fftshift(fft(x_seg, nfft));
        S_welch = S_welch + (abs(X_seg).^2) / (welch_win * U_norm);
    end
    S_welch = S_welch / L_seg;

    % ---- 4. AR(p) 参数模型谱估计（3.2节 算法3.2 Levinson-Durbin + 算法3.3） ----
    r_p = zeros(1, p + 1); % r(0), r(1), ..., r(p)
    for m = 0:p
        r_p(m + 1) = sum(x(m + 1 : N) .* conj(x(1 : N - m))) / N;
    end
    [ar_a, ar_sigma2] = levinson_durbin_custom(r_p);

    % 算法3.3 步骤3：用 FFT 计算 AR 模型功率谱
    A_fft = fftshift(fft(ar_a, nfft));
    S_ar = real(ar_sigma2) ./ max(abs(A_fft).^2, 1e-15);

    out.f_hz = f_hz;
    out.S_per = S_per;
    out.S_bt = S_bt;
    out.S_welch = S_welch;
    out.S_ar = S_ar;
    out.ar_a = ar_a;
    out.ar_sigma2 = ar_sigma2;
    out.r_biased = r_p;
end

function [a, sigma2] = levinson_durbin_custom(r)
% LEVINSON_DURBIN_CUSTOM 严格实现第3章 算法3.2（支持复平稳随机过程）
% 输入 r = [r(0), r(1), ..., r(p)]
% 输出 a = [1, a_1, ..., a_p], sigma2 = 输入白噪声方差估计

    p = numel(r) - 1;
    a_prev = [];
    sigma2 = real(r(1)); % r(0)

    for m = 1:p
        if m == 1
            num = r(2); % r(1)
        else
            % r(m) + sum_{k=1}^{m-1} a_{m-1}(k) * r(m-k)
            num = r(m + 1) + sum(a_prev .* r(m:-1:2));
        end
        kappa = -num / max(sigma2, 1e-15); % 反射系数
        if m == 1
            a_curr = kappa;
        else
            a_curr = [a_prev + kappa * conj(fliplr(a_prev)), kappa];
        end
        sigma2 = real((1 - abs(kappa)^2) * sigma2);
        a_prev = a_curr;
    end
    a = [1, a_prev];
end
