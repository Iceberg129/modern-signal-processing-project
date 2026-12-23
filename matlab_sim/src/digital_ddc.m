function [u_bb, u_I, u_Q, h_lpf] = digital_ddc(x_if, fs_if, fc, decim, fir_order, cutoff_norm, cfo_hz, cpo_rad)
% DIGITAL_DDC 第1章 1.7.2-1.7.3节 数字正交解调与载波失配仿真（纯手写实现）
% 输入:
%   x_if        - 离散实高频接收信号 (1 x N_if)
%   fs_if       - 高频采样率 (Hz)
%   fc          - 信号标称载波频率 (Hz)
%   decim       - 解调后抽取倍数
%   fir_order   - 线性相位低通FIR滤波器阶数（偶数）
%   cutoff_norm - 低通归一化截止频率 (相对于 fs_if/2)
%   cfo_hz      - 本地载波频偏 (Hz)，默认 0（本振设为 fc+cfo_hz；按第1章P118-P121符号约定
%                 Delta_omega = omega_0 - omega_lo = -2*pi*cfo_hz/fs_if，正 cfo_hz 使基带频移 -cfo_hz）
%   cpo_rad     - 本地载波初相偏 (rad)，默认 0（本振初相 +cpo_rad，基带相移 Delta_phi = -cpo_rad）
% 输出:
%   u_bb        - 解调抽取后的基带复包络 u(n) = u_I(n) + j*u_Q(n)
%   u_I, u_Q    - 同相分量与正交分量
%   h_lpf       - 自编窗函数法线性相位低通FIR滤波器冲激响应

    if nargin < 7 || isempty(cfo_hz), cfo_hz = 0; end
    if nargin < 8 || isempty(cpo_rad), cpo_rad = 0; end
    assert(mod(fir_order, 2) == 0 && fir_order > 0, 'digital_ddc:InvalidFirOrder', ...
        'fir_order 必须为正偶数，以保证对称线性相位 FIR 滤波器具有整数群时延 tau = fir_order/2。');

    x_if = x_if(:).';
    N_if = numel(x_if);
    n = 0:(N_if - 1);

    % 1. 本地数字正交振荡器（按第1章 P119 框图在本振注入 fc+cfo_hz 与 +cpo_rad）
    %    积化和差后基带附加相位为 (omega_0 - omega_lo)*n - cpo_rad = Delta_omega*n + Delta_phi，
    %    其中 Delta_omega = omega_0 - omega_lo = -2*pi*cfo_hz/fs_if（对应第1章 P118-P121 公式）
    omega_lo = 2 * pi * (fc + cfo_hz) / fs_if;
    lo_I =  2 * cos(omega_lo * n + cpo_rad);
    lo_Q = -2 * sin(omega_lo * n + cpo_rad);

    mix_I = x_if .* lo_I;
    mix_Q = x_if .* lo_Q;

    % 2. 纯手写窗函数法设计线性相位低通FIR滤波器
    %    理想低通冲激响应见第1章 P45，线性相位群时延 tau=M/2 见第1章 P90-P93，海明窗见第3章 P34
    M = fir_order;
    tau = M / 2;
    k = 0:M;
    wc = pi * cutoff_norm;
    m = k - tau;
    h_ideal = zeros(1, M + 1);
    idx0 = (m == 0);
    h_ideal(idx0) = wc / pi;
    h_ideal(~idx0) = sin(wc * m(~idx0)) ./ (pi * m(~idx0));
    w_hamm = 0.54 - 0.46 * cos(2 * pi * k / M);
    h_lpf = h_ideal .* w_hamm;
    h_lpf = h_lpf / sum(h_lpf); % 直流增益归一化为 1

    % 3. 滤波并补偿线性相位群时延 tau = M/2
    y_I_full = conv(mix_I, h_lpf);
    y_Q_full = conv(mix_Q, h_lpf);
    y_I = y_I_full(tau + 1 : tau + N_if);
    y_Q = y_Q_full(tau + 1 : tau + N_if);

    % 4. 抽取得到基带离散复包络
    u_I = y_I(1:decim:end);
    u_Q = y_Q(1:decim:end);
    u_bb = u_I + 1j * u_Q;
end
