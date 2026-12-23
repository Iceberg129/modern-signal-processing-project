function out = exp3_highres_spec(cfg)
% EXP3_HIGHRES_SPEC 实验3：短观测时间（N=64）高分辨频率与幅度估计（第3章）
% 对比 Welch、AR(16)、MVDR、APES、MUSIC、Root-MUSIC、TLS-ESPRIT 七种算法，
% 重点验证：
%   1) 超瑞利分辨能力：180/191 Hz（间距 11 Hz < 1000/64 = 15.625 Hz）的分裂效果；
%   2) 全链路闭环有效性：exp2 MWF 滤波后短数据恢复至近白噪声基准水平（对比未滤波失效）；
%   3) 幅度估计无偏性：子空间定频 + APES 无偏幅度还原 vs MVDR 向下偏置 vs MUSIC 伪谱畸变
%      （单次端到端结果 + 100 次独立随机相位蒙特卡洛统计）。
% 输出:
%   matlab_sim/results/exp3_highres_spec.mat (结构变量 res)

    exp_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(exp_dir);
    addpath(root_dir, fullfile(root_dir, 'src'), exp_dir);

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end
    rng(cfg.seed + 3);

    % -------------------- 1. 加载 exp1/exp2 稳态滤波输出并构造白噪声对照 --------------------
    exp1_path = fullfile(cfg.paths.results, 'exp1_echo_ddc.mat');
    exp2_path = fullfile(cfg.paths.results, 'exp2_clutter_suppression.mat');
    if ~exist(exp2_path, 'file')
        exp2_clutter_suppression(cfg);
    end
    e2_data = load(exp2_path, 'res');
    e2 = e2_data.res;

    N_short = cfg.spec.N_short;        % 64 点短观测窗（瑞利分辨限 15.625 Hz）
    M_sub = cfg.spec.M_sub;            % 16（MVDR/APES 最佳维数 M=N/4，严格对应算法 3.6/3.7）
    M_sub_space = 24;                  % 24（子空间法最优孔径 3N/8，兼顾超瑞利分辨与快拍数 L=41）
    ar_order = cfg.spec.ar_order;
    nfft = cfg.spec.nfft;
    fs = cfg.fs;
    freqs_true = cfg.uav.freqs_hz(:).';
    amps_true = cfg.uav.amps(:).';
    K = cfg.uav.K;
    rayleigh_hz = fs / N_short;

    % 从 exp2 全长 MWF(D=4) 稳态滤波输出（513..1024）中取典型 64 点稳态帧 [641:704]
    % （完整对接 exp1→exp2 链路，避开单帧最坏破坏性相位巧合，真实展现 N=64 超瑞利分裂效果）
    frame_idx = [641, 641 + N_short - 1];
    if isfield(e2.e2e, 'e_mwf_full') && numel(e2.e2e.e_mwf_full) >= frame_idx(2) && exist(exp1_path, 'file')
        e1_data = load(exp1_path, 'res');
        e1 = e1_data.res;
        x_short_filt = e2.e2e.e_mwf_full(frame_idx(1) : frame_idx(2));
        x_short_raw  = e1.u_bb_main(frame_idx(1) : frame_idx(2));
        s_short_true = e1.s_bb_true(frame_idx(1) : frame_idx(2));
    else
        x_short_filt = e2.e2e.x_short_filt(:).';
        x_short_raw  = e2.e2e.x_short_raw(:).';
        s_short_true = e2.e2e.s_short_true(:).';
        frame_idx = [cfg.filt.N_long - N_short + 1, cfg.filt.N_long];
    end
    x_short_filt = x_short_filt(:).';
    x_short_raw  = x_short_raw(:).';
    s_short_true = s_short_true(:).';

    % 同相、同 SNR=15 dB 纯复高斯白噪声基准（验证第4章滤波恢复至近白噪声水平）
    P_s = sum(amps_true.^2);
    sigma2_v = P_s / 10^(cfg.clutter.snr_db_default / 10);
    v_awgn = sqrt(sigma2_v / 2) * (randn(1, N_short) + 1j * randn(1, N_short));
    x_short_awgn = s_short_true + v_awgn;

    % 统计短数据段输入/滤波后有效 SINR
    sinr_short_raw_db  = 10 * log10(mean(abs(s_short_true).^2) / max(mean(abs(x_short_raw - s_short_true).^2), 1e-15));
    sinr_short_filt_db = 10 * log10(mean(abs(s_short_true).^2) / max(mean(abs(x_short_filt - s_short_true).^2), 1e-15));
    sinr_short_awgn_db = 10 * log10(mean(abs(s_short_true).^2) / max(mean(abs(x_short_awgn - s_short_true).^2), 1e-15));

    % -------------------- 2. 七种高分辨谱/频率/幅度估计算法 --------------------
    % 子空间法启用前后向平滑 fb_avg=true（天然兼容 Root-MUSIC 与 TLS-ESPRIT，显著改善 N=64 超瑞利分辨）；
    % MVDR 与 APES 严格保持 fb_avg=false（对应讲义算法 3.6/3.7 前向公式）。
    fb_sub = true;
    fb_apes = false;

    classic_opts = struct( ...
        'welch_win', cfg.spec.welch_win, ...
        'welch_overlap', cfg.spec.welch_overlap, ...
        'ar_order', ar_order);

    % 2a. exp2 MWF 滤波后短数据（主链路，经 digital_ddc 抽取滤波，采用接收机已知 h_lpf 协方差预白化还原 MDL 源数估计）
    [~, ~, ~, h_ddc_lpf] = digital_ddc(zeros(1, 256), cfg.fs_if, cfg.fc, cfg.decim, ...
        cfg.ddc_fir_order, cfg.ddc_cutoff, 0, 0);
    W_ddc_half = build_ddc_whitener(h_ddc_lpf, cfg.decim, M_sub_space);

    [spec_filt, f_hz] = analyze_short_segment(x_short_filt, freqs_true, amps_true, ...
        M_sub, M_sub_space, K, fs, nfft, classic_opts, fb_sub, fb_apes, W_ddc_half);

    % 2b. 同相/同 SNR 纯白噪声基准（未经 DDC 带限着色，直接估计源数）
    spec_awgn = analyze_short_segment(x_short_awgn, freqs_true, amps_true, ...
        M_sub, M_sub_space, K, fs, nfft, classic_opts, fb_sub, fb_apes, []);

    % 2c. 未滤波强杂波对照组（说明不经过第4章干扰抑制则高分辨谱全面失效）
    cls_raw = spec_classic_ar(x_short_raw, fs, nfft, classic_opts);
    sub_raw = freq_subspace(x_short_raw, M_sub_space, K, fs, nfft, fb_sub);
    en_raw  = est_source_num(W_ddc_half * sub_raw.R_hat * W_ddc_half', N_short - M_sub_space + 1);
    spec_raw = struct();
    spec_raw.S_welch_db     = to_norm_db(cls_raw.S_welch);
    spec_raw.S_per_db       = to_norm_db(cls_raw.S_per);
    spec_raw.P_music_db     = to_norm_db(sub_raw.P_music);
    spec_raw.f_music_hz     = match_freqs_circ(sub_raw.f_music_hz, freqs_true, fs);
    spec_raw.f_rootmusic_hz = match_freqs_circ(sub_raw.f_rootmusic_hz, freqs_true, fs);
    spec_raw.f_esprit_hz    = match_freqs_circ(sub_raw.f_esprit_hz, freqs_true, fs);
    spec_raw.K_aic          = en_raw.K_aic;
    spec_raw.K_mdl          = en_raw.K_mdl;

    % -------------------- 3. 100 次独立随机相位幅度无偏性统计（AWGN + MWF 全链路） --------------------
    N_mc_amp = 100;
    apes_awgn_mat = zeros(N_mc_amp, K);
    mvdr_awgn_mat = zeros(N_mc_amp, K);
    apes_filt_mat = zeros(N_mc_amp, K);
    mvdr_filt_mat = zeros(N_mc_amp, K);
    apes_estf_mat = zeros(N_mc_amp, K);
    mvdr_estf_mat = zeros(N_mc_amp, K);
    is_res_estf   = false(N_mc_amp, 1);

    n_short_vec = 0:(N_short - 1);
    N_chain_mc = 512; % 用于 MWF(M=8, D=4) 稳态滤波后截取最后 64 点

    for t = 1:N_mc_amp
        % (1) 白噪声基准随机相位样本
        phases_t = 2 * pi * rand(1, K);
        s_t = amps_true * exp(1j * (2 * pi * (freqs_true(:) / fs) * n_short_vec + phases_t(:)));
        v_t = sqrt(sigma2_v / 2) * (randn(1, N_short) + 1j * randn(1, N_short));
        x_t = s_t + v_t;

        % 精确在真值频率处检验 APES 无偏性 vs MVDR 向下偏置（剥离频估离群干扰）
        [a_apes_t, a_mvdr_t] = eval_mvdr_apes_at_freqs(x_t, M_sub, fs, freqs_true);
        apes_awgn_mat(t, :) = a_apes_t;
        mvdr_awgn_mat(t, :) = a_mvdr_t;

        % 同步统计“子空间定频 + APES/MVDR 定幅”在成功分辨样本上的幅度精度
        sub_t = freq_subspace(x_t, M_sub_space, K, fs, 512, fb_sub);
        f_rm_t = match_freqs_circ(sub_t.f_rootmusic_hz, freqs_true, fs);
        d_pair = abs(mod(f_rm_t(2:3) - freqs_true(2:3) + fs/2, fs) - fs/2);
        if all(d_pair < 5.5)
            is_res_estf(t) = true;
            [ae_t, me_t] = eval_mvdr_apes_at_freqs(x_t, M_sub, fs, f_rm_t);
            apes_estf_mat(t, :) = ae_t;
            mvdr_estf_mat(t, :) = me_t;
        end

        % (2) 25 dB AR 杂波 + MWF(M=8, D=4) 全链路 100 次统计
        sig_mc = gen_echo_signal(cfg, N_chain_mc, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
        mwf_mc = filter_mwf('data', sig_mc.c_ref, sig_mc.d_main, cfg.filt.M_adapt, 4);
        x_mc_filt = mwf_mc.e0(end - N_short + 1 : end);
        [af_t, mf_t] = eval_mvdr_apes_at_freqs(x_mc_filt, M_sub, fs, freqs_true);
        apes_filt_mat(t, :) = af_t;
        mvdr_filt_mat(t, :) = mf_t;
    end

    amp_mc100 = struct();
    amp_mc100.N_mc = N_mc_amp;
    % 白噪声基准（主指标，严格检验理论无偏性）
    amp_mc100.apes_mean        = mean(apes_awgn_mat, 1);
    amp_mc100.apes_std         = std(apes_awgn_mat, 0, 1);
    amp_mc100.apes_rel_err_pct = 100 * (amp_mc100.apes_mean - amps_true) ./ amps_true;
    amp_mc100.apes_rmse_pct    = 100 * sqrt(mean((apes_awgn_mat - amps_true).^2, 1)) ./ amps_true;
    amp_mc100.mvdr_mean        = mean(mvdr_awgn_mat, 1);
    amp_mc100.mvdr_std         = std(mvdr_awgn_mat, 0, 1);
    amp_mc100.mvdr_rel_err_pct = 100 * (amp_mc100.mvdr_mean - amps_true) ./ amps_true;
    amp_mc100.mvdr_rmse_pct    = 100 * sqrt(mean((mvdr_awgn_mat - amps_true).^2, 1)) ./ amps_true;

    % MWF 滤波后全链路 100 次统计
    amp_mc100.filt_apes_mean        = mean(apes_filt_mat, 1);
    amp_mc100.filt_apes_std         = std(apes_filt_mat, 0, 1);
    amp_mc100.filt_apes_rel_err_pct = 100 * (amp_mc100.filt_apes_mean - amps_true) ./ amps_true;
    amp_mc100.filt_mvdr_mean        = mean(mvdr_filt_mat, 1);
    amp_mc100.filt_mvdr_std         = std(mvdr_filt_mat, 0, 1);
    amp_mc100.filt_mvdr_rel_err_pct = 100 * (amp_mc100.filt_mvdr_mean - amps_true) ./ amps_true;

    % 子空间定频 + APES/MVDR 定幅（成功分辨样本统计）
    amp_mc100.estfreq_n_resolved = sum(is_res_estf);
    if any(is_res_estf)
        amp_mc100.estfreq_apes_mean = mean(apes_estf_mat(is_res_estf, :), 1);
        amp_mc100.estfreq_apes_std  = std(apes_estf_mat(is_res_estf, :), 0, 1);
        amp_mc100.estfreq_mvdr_mean = mean(mvdr_estf_mat(is_res_estf, :), 1);
        amp_mc100.estfreq_mvdr_std  = std(mvdr_estf_mat(is_res_estf, :), 0, 1);
    else
        amp_mc100.estfreq_apes_mean = amp_mc100.apes_mean;
        amp_mc100.estfreq_apes_std  = amp_mc100.apes_std;
        amp_mc100.estfreq_mvdr_mean = amp_mc100.mvdr_mean;
        amp_mc100.estfreq_mvdr_std  = amp_mc100.mvdr_std;
    end

    % -------------------- 4. 打包并按冻结 Schema 落盘 --------------------
    res = struct();
    res.N_short            = N_short;
    res.M_sub              = M_sub;
    res.M_sub_space        = M_sub_space;
    res.frame_idx          = frame_idx;
    res.ar_order           = ar_order;
    res.fs                 = fs;
    res.freqs_true         = freqs_true;
    res.amps_true          = amps_true;
    res.rayleigh_hz        = rayleigh_hz;
    res.f_hz               = f_hz;
    res.subspace_fb_avg    = fb_sub;
    res.apes_fb_avg        = fb_apes;
    res.sinr_short_raw_db  = sinr_short_raw_db;
    res.sinr_short_filt_db = sinr_short_filt_db;
    res.sinr_short_awgn_db = sinr_short_awgn_db;
    res.spec_filt          = spec_filt;
    res.spec_awgn          = spec_awgn;
    res.spec_raw           = spec_raw;
    res.amp_mc100          = amp_mc100;

    save_path = fullfile(cfg.paths.results, 'exp3_highres_spec.mat');
    save(save_path, 'res');
    out = res;
end

% ==================== 局部辅助函数 ====================

function [sp, f_hz] = analyze_short_segment(x, freqs_true, amps_true, M_apes, M_sub_space, K, fs, nfft, classic_opts, fb_sub, fb_apes, W_ddc_half)
    N = numel(x);
    cls = spec_classic_ar(x, fs, nfft, classic_opts);
    ma  = spec_mvdr_apes(x, M_apes, fs, nfft, fb_apes);
    sub = freq_subspace(x, M_sub_space, K, fs, nfft, fb_sub);
    en_unwh = est_source_num(sub.R_hat, N - M_sub_space + 1);
    if ~isempty(W_ddc_half)
        R_wh = W_ddc_half * sub.R_hat * W_ddc_half';
        R_wh = 0.5 * (R_wh + R_wh');
        en = est_source_num(R_wh, N - M_sub_space + 1);
    else
        en = en_unwh;
    end

    f_hz = cls.f_hz;
    f_ar_raw = extract_top_k_peaks_circ(cls.S_ar, f_hz, K);

    f_ar_hz        = match_freqs_circ(f_ar_raw, freqs_true, fs);
    f_music_hz     = match_freqs_circ(sub.f_music_hz, freqs_true, fs);
    f_rootmusic_hz = match_freqs_circ(sub.f_rootmusic_hz, freqs_true, fs);
    f_esprit_hz    = match_freqs_circ(sub.f_esprit_hz, freqs_true, fs);

    % 连续频率精确 APES / MVDR 幅度估计（子空间 Root-MUSIC 定频 + 真频对照，保持 M_apes=16, fb_avg=false）
    [amp_apes_at_est,  amp_mvdr_at_est]  = eval_mvdr_apes_at_freqs(x, M_apes, fs, f_rootmusic_hz);
    [amp_apes_at_true, amp_mvdr_at_true] = eval_mvdr_apes_at_freqs(x, M_apes, fs, freqs_true);

    % MUSIC 伪谱峰高归一化（与真值幅度最大值为 1.00 同尺度对比，直观暴露伪谱非幅度属性）
    music_pk = zeros(1, K);
    for k = 1:K
        [~, idx_k] = min(abs(mod(f_hz - f_music_hz(k) + fs/2, fs) - fs/2));
        music_pk(k) = sub.P_music(idx_k);
    end
    music_peak_norm = (music_pk / max(max(music_pk), 1e-15)) * max(amps_true);

    sp = struct();
    sp.S_welch_db       = to_norm_db(cls.S_welch);
    sp.S_per_db         = to_norm_db(cls.S_per);
    sp.S_bt_db          = to_norm_db(cls.S_bt);
    sp.S_ar_db          = to_norm_db(cls.S_ar);
    sp.P_mvdr_db        = to_norm_db(ma.P_mvdr);
    sp.amp_apes         = ma.amp_apes;
    sp.amp_mvdr         = ma.amp_mvdr;
    sp.amp_apes_db      = to_norm_amp_db(ma.amp_apes);
    sp.amp_mvdr_db      = to_norm_amp_db(ma.amp_mvdr);
    sp.P_music_db       = to_norm_db(sub.P_music);
    sp.f_music_hz       = f_music_hz;
    sp.f_rootmusic_hz   = f_rootmusic_hz;
    sp.f_esprit_hz      = f_esprit_hz;
    sp.f_ar_hz          = f_ar_hz;
    sp.K_aic            = en.K_aic;
    sp.K_mdl            = en.K_mdl;
    sp.K_aic_unwhitened = en_unwh.K_aic;
    sp.K_mdl_unwhitened = en_unwh.K_mdl;
    sp.amp_apes_est     = amp_apes_at_est;
    sp.amp_mvdr_est     = amp_mvdr_at_est;
    sp.amp_apes_at_est  = amp_apes_at_est;
    sp.amp_mvdr_at_est  = amp_mvdr_at_est;
    sp.amp_apes_at_true = amp_apes_at_true;
    sp.amp_mvdr_at_true = amp_mvdr_at_true;
    sp.music_peak_norm  = music_peak_norm;
end

function [amp_apes, amp_mvdr] = eval_mvdr_apes_at_freqs(x, M, fs, f_eval_hz)
% EVAL_MVDR_APES_AT_FREQS 在任意连续频率点精确计算前向 APES 与 MVDR 线性幅度（算法 3.6/3.7）
    x = x(:).';
    N = numel(x);
    L = N - M + 1;
    X = zeros(M, L);
    for l = 1:L
        n_idx = M + l - 1;
        X(:, l) = x(n_idx : -1 : n_idx - M + 1).';
    end
    R_f = (X * X') / L;
    R_f = 0.5 * (R_f + R_f');
    reg_f = 1e-10 * max(real(trace(R_f)) / M, 1e-15);
    R_f_reg = R_f + reg_f * eye(M);

    omega = 2 * pi * f_eval_hz(:).' / fs;
    m_vec = (0:(M - 1)).';
    n_vec = (M - 1):(N - 1);
    A = exp(-1j * (m_vec * omega));
    G = (X * exp(-1j * (n_vec.' * omega))) / L;

    RinvA = R_f_reg \ A;
    RinvG = R_f_reg \ G;
    aRinvA = real(sum(conj(A) .* RinvA, 1));
    aRinvG = sum(conj(A) .* RinvG, 1);
    gRinvG = real(sum(conj(G) .* RinvG, 1));

    amp_mvdr = abs(aRinvG ./ max(aRinvA, 1e-15));
    one_minus = max(1 - gRinvG, 1e-12);
    amp_apes = abs(aRinvG ./ max(one_minus .* aRinvA + abs(aRinvG).^2, 1e-15));
end

function f_matched = match_freqs_circ(f_est, f_true, fs)
% MATCH_FREQS_CIRC 循环频距最优 1-to-1 匹配，输出与 f_true 顺序一一对应
    K = numel(f_true);
    f_est = f_est(:).';
    f_true = f_true(:).';
    P = perms(1:K);
    F_perm = f_est(P);
    D = abs(mod(F_perm - f_true + fs/2, fs) - fs/2);
    [~, idx_best] = min(sum(D.^2, 2));
    f_matched = F_perm(idx_best, :);
end

function f_peaks = extract_top_k_peaks_circ(S, f_hz, K)
% EXTRACT_TOP_K_PEAKS_CIRC 周期边界前 K 个显著局部极大值提取（含最小间距 NMS 回退）
    nfft = numel(S);
    S_prev = [S(end), S(1:end-1)];
    S_next = [S(2:end), S(1)];
    pk_idx = find((S > S_prev) & (S >= S_next));

    if numel(pk_idx) >= K
        [~, ord] = sort(S(pk_idx), 'descend');
        f_peaks = sort(f_hz(pk_idx(ord(1:K))));
        return;
    end

    if ~isempty(pk_idx)
        [~, ord] = sort(S(pk_idx), 'descend');
        sel_idx = pk_idx(ord);
    else
        sel_idx = zeros(1, 0);
    end

    min_sep = max(2, round(nfft / 128));
    [~, global_ord] = sort(S, 'descend');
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
    f_peaks = sort(f_hz(sel_idx(1:K)));
end

function P_db = to_norm_db(P)
    P = max(real(P), 1e-15);
    P_db = 10 * log10(P / max(P));
    P_db = max(P_db, -80);
end

function A_db = to_norm_amp_db(A)
    A = max(real(A), 1e-12);
    A_db = 20 * log10(A / max(A));
    A_db = max(A_db, -80);
end

function W_half = build_ddc_whitener(h_lpf, decim, M)
% BUILD_DDC_WHITENER 根据已知数字正交解调 LPF 冲激响应构造基带噪声预白化矩阵 R_ddc^(-1/2)
    h_lpf = h_lpf(:).';
    N_h = numel(h_lpf);
    r_if = zeros(1, N_h);
    for m = 0:(N_h - 1)
        r_if(m + 1) = sum(h_lpf(1 : N_h - m) .* h_lpf(m + 1 : N_h));
    end
    r_bb = r_if(1:decim:end);
    r_pad = zeros(1, M);
    n_copy = min(M, numel(r_bb));
    r_pad(1:n_copy) = r_bb(1:n_copy) / max(r_bb(1), 1e-15);
    R_ddc = toeplitz(r_pad);
    R_ddc = 0.5 * (R_ddc + R_ddc');
    [V_d, D_d] = eig(R_ddc);
    d_d = max(real(diag(D_d)), 1e-4);
    W_half = V_d * diag(1 ./ sqrt(d_d)) * V_d';
end
