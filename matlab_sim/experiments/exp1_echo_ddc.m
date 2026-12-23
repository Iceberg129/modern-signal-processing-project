function res = exp1_echo_ddc(cfg)
% EXP1_ECHO_DDC 实验1：低空目标微多普勒回波建模、实中频上变频与数字正交解调验证
% 严格遵循阶段二冻结数据 Schema，纯手写实现（不依赖 Signal Processing Toolbox）
%
% 输入:
%   cfg - 可选配置结构体（缺省时自动调用 config_params() 并配置搜索路径）
% 输出:
%   res - 实验1全部稳态时域/频域/时频/频偏分析结果结构体，同时保存至
%         matlab_sim/results/exp1_echo_ddc.mat (变量名 res)

    exp_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(exp_dir);
    src_dir = fullfile(root_dir, 'src');
    path_list = strsplit(path, pathsep);
    if ~any(strcmpi(path_list, root_dir)), addpath(root_dir); end
    if ~any(strcmpi(path_list, src_dir)),  addpath(src_dir);  end
    if ~any(strcmpi(path_list, exp_dir)),  addpath(exp_dir);  end

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end

    % 统一固定子流随机种子，确保结果 100% 可复现
    rng(cfg.seed + 1);

    % -------------------- 1. 核心参数与加护垫基带信号生成 --------------------
    fs        = cfg.fs;              % 1000 Hz
    decim     = cfg.decim;           % 4
    fs_if     = cfg.fs_if;           % 4000 Hz
    fc        = cfg.fc;              % 1000 Hz
    fir_order = cfg.ddc_fir_order;   % 64 (群时延 tau = 32 中频点 = 8 基带点)
    cutoff    = cfg.ddc_cutoff;      % 0.20 (相对 fs_if/2)
    cfo_hz    = cfg.cfo_demo_hz;     % 12 Hz
    cpo_rad   = cfg.cpo_demo_rad;    % 0.6 rad
    N_long    = cfg.filt.N_long;     % 1024
    nfft      = cfg.spec.nfft;       % 4096

    % 首尾各加 32 点基带护垫（128 中频点），彻底消除插值与 DDC FIR 边沿瞬态
    pad_bb   = 32;
    N_bb_gen = N_long + 2 * pad_bb;  % 1088
    N_if_gen = N_bb_gen * decim;     % 4352

    sig = gen_echo_signal(cfg, N_bb_gen, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);

    % -------------------- 2. 双通道 LTI 实中频上变频 --------------------
    n_if = 0:(N_if_gen - 1);

    % 2.1 目标复包络直接在 fs_if = 4000 Hz 解析合成，严格保证 s_bb_if(1:4:end) == sig.s_bb
    s_bb_if = zeros(1, N_if_gen);
    for k = 1:numel(sig.freqs_hz)
        s_bb_if = s_bb_if + sig.amps(k) * exp(1j * (2 * pi * (sig.freqs_hz(k) / fs_if) * n_if + sig.phases(k)));
    end

    % 2.2 主通道与参考通道杂波采用完全相同的 LTI 零插入 + 64 阶海明窗低通插值
    %     因 LTI 卷积可交换，解调后严格保持 c_main_ddc ≈ h_ch * c_ref_ddc
    interp_order  = 64;
    interp_cutoff = 0.22;
    c_main_if = interp_lti_hamming(sig.c_main, decim, interp_order, interp_cutoff);
    c_ref_if  = interp_lti_hamming(sig.c_ref,  decim, interp_order, interp_cutoff);

    % 2.3 上变频载波（实中频）
    carrier = exp(1j * 2 * pi * (fc / fs_if) * n_if);
    x_if_sig_only     = real(s_bb_if .* carrier);
    x_if_clutter_main = real(c_main_if .* carrier);
    x_if_ref          = real(c_ref_if .* carrier);

    % 先解调纯目标探针获取精确的 h_lpf，用于实中频白噪声方差解析标定
    [u_sig_ideal_pad, ~, ~, h_lpf] = digital_ddc( ...
        x_if_sig_only, fs_if, fc, decim, fir_order, cutoff, 0, 0);

    % 2.4 实中频白噪声方差精确标定：
    %     经 2*cos / -2*sin 正交混频与 LPF 后，基带复噪声方差为 4 * sigma2_v_if * sum(h_lpf.^2)
    sigma2_v_if = sig.sigma2_v / (4 * sum(h_lpf.^2));
    v_if = sqrt(sigma2_v_if) * randn(1, N_if_gen);

    x_if_main = real((s_bb_if + c_main_if) .* carrier) + v_if;

    % -------------------- 3. 理想 vs 频偏/相偏数字正交解调 --------------------
    % 理想解调（cfo = 0, cpo = 0）
    [u_bb_main_pad, ~, ~, ~] = digital_ddc(x_if_main,         fs_if, fc, decim, fir_order, cutoff, 0, 0);
    [u_bb_ref_pad,  ~, ~, ~] = digital_ddc(x_if_ref,          fs_if, fc, decim, fir_order, cutoff, 0, 0);
    [u_clut_pad,    ~, ~, ~] = digital_ddc(x_if_clutter_main, fs_if, fc, decim, fir_order, cutoff, 0, 0);
    [u_noise_pad,   ~, ~, ~] = digital_ddc(v_if,              fs_if, fc, decim, fir_order, cutoff, 0, 0);

    % 载波失配解调（cfo = 12 Hz, cpo = 0.6 rad）
    % 说明：因前面丢弃 pad_bb 个护垫点以取稳态起始时刻 t=0，将本振初相参考点对齐到裁剪后的
    %       n = 0（即扣除护垫段累积相移 2*pi*cfo_hz*pad_bb/fs），使稳态段初相偏严格为 -cpo_rad
    cpo_aligned = cpo_rad - 2 * pi * (cfo_hz / fs) * pad_bb;
    [u_bb_cfo_pad,  ~, ~, ~] = digital_ddc(x_if_main,     fs_if, fc, decim, fir_order, cutoff, cfo_hz, cpo_aligned);
    [u_sig_cfo_pad, ~, ~, ~] = digital_ddc(x_if_sig_only, fs_if, fc, decim, fir_order, cutoff, cfo_hz, cpo_aligned);

    % 统一裁剪首尾 pad_bb = 32 点，获得精确 N_long = 1024 稳态基带序列
    idx_trim = (pad_bb + 1) : (pad_bb + N_long);
    s_bb_true   = sig.s_bb(idx_trim);
    c_main_true = sig.c_main(idx_trim);
    u_bb_main   = u_bb_main_pad(idx_trim);
    u_bb_ref    = u_bb_ref_pad(idx_trim);
    u_bb_cfo    = u_bb_cfo_pad(idx_trim);
    u_sig_ideal = u_sig_ideal_pad(idx_trim);
    u_sig_cfo   = u_sig_cfo_pad(idx_trim);
    u_clut_ddc  = u_clut_pad(idx_trim);
    u_noise_ddc = u_noise_pad(idx_trim);

    % 对齐稳态起点 t=0 的实中频局部波形（前 40 ms，160 点）与基带时间轴
    idx_if_start = pad_bb * decim + 1;
    n_zoom = 160;
    t_if_zoom = (0:(n_zoom - 1)) / fs_if;
    x_if_zoom = x_if_main(idx_if_start : idx_if_start + n_zoom - 1);
    t_bb      = (0:(N_long - 1)) / fs;

    % -------------------- 4. 功率谱与第 2 章 AR(3) 理论杂波谱 --------------------
    f_psd = (-nfft/2 : nfft/2 - 1) * (fs / nfft);

    psd_bb_ideal_db  = calc_hamming_psd_db(u_bb_main,   nfft);
    psd_bb_cfo_db    = calc_hamming_psd_db(u_bb_cfo,    nfft);
    psd_sig_ideal_db = calc_hamming_psd_db(u_sig_ideal, nfft);
    psd_sig_cfo_db   = calc_hamming_psd_db(u_sig_cfo,   nfft);

    % 第 2 章 AR(3) + 传播信道理论杂波谱（按目标 CSR 标定，确保与实测周期图同口径对齐）
    A_fft = fftshift(fft(cfg.clutter.ar_a, nfft));
    H_fft = fftshift(fft(cfg.clutter.channel_h(:).', nfft));
    S_clutter_shape = (abs(H_fft).^2) ./ max(abs(A_fft).^2, 1e-15);
    P_c_target = sig.P_s * 10^(cfg.clutter.csr_db / 10);
    S_clutter_th = S_clutter_shape * (P_c_target / mean(S_clutter_shape));
    psd_clutter_th_db = 10 * log10(max(S_clutter_th, 1e-15));

    % -------------------- 5. 纯手写海明窗 STFT（win=64, hop=8, nfft=256） --------------------
    [stft_t, stft_f, stft_mag_db] = compute_stft_hamming(u_bb_main, fs, 64, 8, 256);

    % -------------------- 6. 解调保真度与载波失配定量校验 --------------------
    % 6.1 理想解调纯目标复包络相对误差
    ddc_rel_err = norm(u_sig_ideal - s_bb_true) / norm(s_bb_true);

    % 6.2 相位差线性斜率与截距验证（前 200 基带点）
    phase_diff_n = 0:199;
    phase_diff_theory = -2 * pi * (cfo_hz / fs) * phase_diff_n - cpo_rad;
    % 计算复包络逐点相位差并解卷绕（将首点对齐至 [-pi, pi] 的理论分支）
    ratio_sig = u_sig_cfo(1:200) ./ u_sig_ideal(1:200);
    phase_diff_meas = unwrap(angle(ratio_sig));
    % 修正可能存在的 2*pi 整周期分支偏移，保证与理论初相同一支
    k_branch = round((phase_diff_meas(1) - phase_diff_theory(1)) / (2 * pi));
    phase_diff_meas = phase_diff_meas - 2 * pi * k_branch;

    p_fit = polyfit(phase_diff_n, phase_diff_meas, 1);
    slope_meas     = p_fit(1);
    intercept_meas = p_fit(2);
    slope_theory   = -2 * pi * (cfo_hz / fs);
    phase_slope_err     = abs(slope_meas - slope_theory);
    phase_intercept_err = abs(intercept_meas - (-cpo_rad));

    % 6.3 频偏验证：在 4 个目标真实频点邻域内做细化抛物线插值峰检，对比理想 vs 频偏组
    freqs_true = sig.freqs_hz;
    freqs_ideal_meas = zeros(1, numel(freqs_true));
    freqs_cfo_meas   = zeros(1, numel(freqs_true));
    for k = 1:numel(freqs_true)
        freqs_ideal_meas(k) = find_peak_near_hz(f_psd, psd_sig_ideal_db, freqs_true(k), 4.0);
        freqs_cfo_meas(k)   = find_peak_near_hz(f_psd, psd_sig_cfo_db,   freqs_true(k) - cfo_hz, 4.0);
    end
    freq_shifts_each   = freqs_cfo_meas - freqs_ideal_meas;
    meas_freq_shift_hz = mean(freq_shifts_each);

    % 6.4 解调后基带实测 SNR 与 CSR
    snr_bb_meas_db = 10 * log10(mean(abs(u_sig_ideal).^2) / mean(abs(u_noise_ddc).^2));
    csr_bb_meas_db = 10 * log10(mean(abs(u_clut_ddc).^2)  / mean(abs(u_sig_ideal).^2));

    % -------------------- 7. 严格按冻结 Schema 打包输出并落盘 --------------------
    res.fs        = fs;
    res.fs_if     = fs_if;
    res.fc        = fc;
    res.decim     = decim;
    res.N_long    = N_long;
    res.cfo_hz    = cfo_hz;
    res.cpo_rad   = cpo_rad;
    res.h_lpf     = h_lpf;

    res.t_if_zoom = t_if_zoom;
    res.x_if_zoom = x_if_zoom;
    res.t_bb      = t_bb;

    res.s_bb_true   = s_bb_true;
    res.c_main_true = c_main_true;
    res.u_bb_main   = u_bb_main;
    res.u_bb_ref    = u_bb_ref;
    res.u_bb_cfo    = u_bb_cfo;
    res.u_sig_ideal = u_sig_ideal;
    res.u_sig_cfo   = u_sig_cfo;

    res.f_psd             = f_psd;
    res.psd_bb_ideal_db   = psd_bb_ideal_db;
    res.psd_bb_cfo_db     = psd_bb_cfo_db;
    res.psd_sig_ideal_db  = psd_sig_ideal_db;
    res.psd_sig_cfo_db    = psd_sig_cfo_db;
    res.psd_clutter_th_db = psd_clutter_th_db;

    res.stft_t      = stft_t;
    res.stft_f      = stft_f;
    res.stft_mag_db = stft_mag_db;

    res.phase_diff_n      = phase_diff_n;
    res.phase_diff_meas   = phase_diff_meas;
    res.phase_diff_theory = phase_diff_theory;

    metrics.ddc_rel_err         = ddc_rel_err;
    metrics.meas_freq_shift_hz  = meas_freq_shift_hz;
    metrics.phase_slope_err     = phase_slope_err;
    metrics.snr_bb_meas_db      = snr_bb_meas_db;
    metrics.csr_bb_meas_db      = csr_bb_meas_db;
    metrics.freqs_ideal_meas    = freqs_ideal_meas;
    metrics.freqs_cfo_meas      = freqs_cfo_meas;
    metrics.freq_shifts_each    = freq_shifts_each;
    metrics.phase_slope_meas    = slope_meas;
    metrics.phase_slope_theory  = slope_theory;
    metrics.phase_intercept_meas = intercept_meas;
    metrics.phase_intercept_err = phase_intercept_err;
    res.metrics = metrics;

    save_path = fullfile(cfg.paths.results, 'exp1_echo_ddc.mat');
    save(save_path, 'res');

    fprintf('[EXP1] 完成并保存: %s\n', save_path);
    fprintf('       DDC相对误差 = %.4f%% (<0.5%%), 实测频移 = %.4f Hz (理论 -%.1f Hz)\n', ...
        ddc_rel_err * 100, meas_freq_shift_hz, cfo_hz);
    fprintf('       相位斜率误差 = %.3e rad/sample, 截距 = %.4f rad (理论 -%.4f rad)\n', ...
        phase_slope_err, intercept_meas, cpo_rad);
    fprintf('       解调基带实测 SNR = %.2f dB (标称 %.1f dB), CSR = %.2f dB (标称 %.1f dB)\n', ...
        snr_bb_meas_db, cfg.clutter.snr_db_default, csr_bb_meas_db, cfg.clutter.csr_db);
end

% ======================== 内部纯手写辅助函数 ========================

function y_up = interp_lti_hamming(x_bb, decim, fir_order, cutoff_norm)
% INTERP_LTI_HAMMING 零插入 + 线性相位海明窗低通插值（纯手写，补偿整数群时延）
    x_bb = x_bb(:).';
    N_bb = numel(x_bb);
    N_up = N_bb * decim;

    x_zero = zeros(1, N_up);
    x_zero(1:decim:end) = x_bb;

    M = fir_order;
    tau = M / 2;
    k = 0:M;
    m = k - tau;
    wc = pi * cutoff_norm;
    h_ideal = zeros(1, M + 1);
    idx0 = (m == 0);
    h_ideal(idx0) = wc / pi;
    h_ideal(~idx0) = sin(wc * m(~idx0)) ./ (pi * m(~idx0));
    w_hamm = 0.54 - 0.46 * cos(2 * pi * k / M);
    h_up = h_ideal .* w_hamm;
    h_up = decim * h_up / sum(h_up); % 直流增益 = decim，严格保持幅值与功率

    y_full = conv(x_zero, h_up);
    y_up = y_full(tau + 1 : tau + N_up);
end

function psd_db = calc_hamming_psd_db(x, nfft)
% CALC_HAMMING_PSD_DB 海明窗加权周期图功率谱密度（纯手写，功率归一化）
    x = x(:).';
    N = numel(x);
    k = 0:(N - 1);
    w = 0.54 - 0.46 * cos(2 * pi * k / max(N - 1, 1));
    U = sum(w.^2);
    X = fftshift(fft(x .* w, nfft));
    S = (abs(X).^2) / U;
    psd_db = 10 * log10(max(S, 1e-15));
end

function [stft_t, stft_f, stft_mag_db] = compute_stft_hamming(x, fs, win_len, hop, nfft)
% COMPUTE_STFT_HAMMING 纯手写短时傅里叶变换（海明窗，双边中心化频率）
    x = x(:).';
    N = numel(x);
    starts = 1 : hop : (N - win_len + 1);
    N_t = numel(starts);

    k = 0:(win_len - 1);
    w = 0.54 - 0.46 * cos(2 * pi * k / max(win_len - 1, 1));
    U = sum(w.^2);

    stft_t = ((starts - 1) + (win_len - 1) / 2) / fs;
    stft_f = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    stft_mag_db = zeros(nfft, N_t);

    for j = 1:N_t
        seg = x(starts(j) : starts(j) + win_len - 1) .* w;
        X_f = fftshift(fft(seg, nfft));
        stft_mag_db(:, j) = 10 * log10(max((abs(X_f).^2) / U, 1e-15));
    end
end

function f_peak = find_peak_near_hz(f_axis, spec_db, f_center, half_bw)
% FIND_PEAK_NEAR_HZ 在目标频点邻域搜索谱峰并作 3 点二次插值精化频率
    mask = abs(f_axis - f_center) <= half_bw;
    idxs = find(mask);
    [~, rel_i] = max(spec_db(idxs));
    idx_pk = idxs(rel_i);
    df = f_axis(2) - f_axis(1);
    if idx_pk > 1 && idx_pk < numel(f_axis)
        y1 = spec_db(idx_pk - 1);
        y2 = spec_db(idx_pk);
        y3 = spec_db(idx_pk + 1);
        denom = (y1 - 2 * y2 + y3);
        if abs(denom) > 1e-12
            delta = 0.5 * (y1 - y3) / denom;
            delta = max(min(delta, 0.5), -0.5);
        else
            delta = 0;
        end
        f_peak = f_axis(idx_pk) + delta * df;
    else
        f_peak = f_axis(idx_pk);
    end
end
