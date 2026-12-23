function out = gen_echo_signal(cfg, N, target_type, csr_db, snr_db)
% GEN_ECHO_SIGNAL 生成低空目标（无人机/飞鸟）模拟回波与强AR相关背景干扰
% 输入:
%   cfg         - 配置结构体 (来自 config_params)
%   N           - 基带观测数据长度
%   target_type - 'uav' 或 'bird'
%   csr_db      - 背景干扰与有用信号功率比 (dB)
%   snr_db      - 有用信号与高斯白噪声功率比 (dB)
% 输出结构体 out 包含:
%   s_bb        - 纯净目标基带复信号 (1 x N)
%   c_main      - 主观测中的强AR相关背景干扰 (1 x N)
%   c_ref       - 参考输入通道信号 u(n) (1 x N)
%   v_main      - 主观测加性复高斯白噪声 (1 x N)
%   d_main      - 主观测总信号 d(n) = s_bb + c_main + v_main (1 x N)
%   freqs_hz    - 真实目标频率列表 (Hz)
%   amps        - 真实目标幅度列表
%   phases      - 随机初始相位 (rad)

    if strcmpi(target_type, 'uav')
        freqs_hz = cfg.uav.freqs_hz;
        amps = cfg.uav.amps;
    elseif strcmpi(target_type, 'bird')
        freqs_hz = cfg.bird.freqs_hz;
        amps = cfg.bird.amps;
    else
        error('未知目标类型: %s，请使用 ''uav'' 或 ''bird''。', target_type);
    end

    K = numel(freqs_hz);
    n = 0:(N - 1);
    phases = 2 * pi * rand(1, K);

    % 1. 生成目标多频率复基带信号（经典微多普勒离散谐波模型，解调后为复正弦叠加）
    s_bb = zeros(1, N);
    for k = 1:K
        s_bb = s_bb + amps(k) * exp(1j * (2 * pi * (freqs_hz(k) / cfg.fs) * n + phases(k)));
    end
    P_s = sum(amps.^2); % 理论目标平均功率

    % 2. 按第2章2.4.2节 AR(p) 模型生成强相关地物背景干扰源
    n_burn = 500; % 丢弃初始瞬态，确保平稳
    N_tot = N + n_burn + numel(cfg.clutter.channel_h);
    w_ar = (randn(1, N_tot) + 1j * randn(1, N_tot)) / sqrt(2);
    c_src = filter(1, cfg.clutter.ar_a, w_ar);
    c_src = c_src(n_burn + 1 : end);

    % 通过传播信道生成主观测背景干扰，与参考源保持线性相关
    h_ch = cfg.clutter.channel_h(:).';
    c_main_raw = filter(h_ch, 1, c_src);
    L_trim = numel(h_ch);
    c_src_aligned = c_src(L_trim + 1 : L_trim + N);
    c_main_aligned = c_main_raw(L_trim + 1 : L_trim + N);

    % 按给定干扰信号比 csr_db 缩放背景干扰功率
    P_c_target = P_s * 10^(csr_db / 10);
    scale_c = sqrt(P_c_target / mean(abs(c_main_aligned).^2));
    c_main = c_main_aligned * scale_c;
    c_ref_clean = c_src_aligned * scale_c;

    % 参考输入通道加入微弱独立观测白噪声
    P_ref = mean(abs(c_ref_clean).^2);
    sigma2_ref = P_ref / 10^(cfg.clutter.ref_snr_db / 10);
    v_ref = sqrt(sigma2_ref / 2) * (randn(1, N) + 1j * randn(1, N));
    c_ref = c_ref_clean + v_ref;

    % 3. 主观测加入复高斯白噪声（按目标信噪比 snr_db 设定）
    sigma2_v = P_s / 10^(snr_db / 10);
    v_main = sqrt(sigma2_v / 2) * (randn(1, N) + 1j * randn(1, N));

    d_main = s_bb + c_main + v_main;

    % 打包输出
    out.s_bb = s_bb;
    out.c_main = c_main;
    out.c_ref = c_ref;
    out.v_main = v_main;
    out.d_main = d_main;
    out.freqs_hz = freqs_hz;
    out.amps = amps;
    out.phases = phases;
    out.P_s = P_s;
    out.sigma2_v = sigma2_v;
    out.h_ch = h_ch;
end
