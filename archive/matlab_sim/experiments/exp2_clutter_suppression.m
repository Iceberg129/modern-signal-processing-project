function res = exp2_clutter_suppression(cfg)
% EXP2_CLUTTER_SUPPRESSION 实验2：强相关杂波自适应抑制、小样本降秩 MWF 与目标保幅对比
% 严格遵循阶段二冻结数据 Schema，纯手写实现（不依赖 Signal Processing Toolbox）
%
% 包含四大部分:
%   Part A (learn)       - M=8 阶 100 次集总平均学习曲线（SD/LMS/NLMS/VSS-LMS/Leaky-LMS/维纳/MWF/LP）
%                          及特征值稳定界核验 (lambda_max, tr_R, 2/lambda_max)
%   Part B (e2e)         - 承接 exp1 解调实中频输出，执行全链路抑制并截取 64 点稳态基带交付 exp3
%   Part C (small_sample)- M_high=16 小样本训练 + 独立测试集(N_test=2000) 评估 MWF(D=1..16) vs 维纳 vs LP vs Oracle
%   Part D (amp_preserve)- 目标 4 频点保幅定量对比（双通道 MWF/NLMS 无失真 vs 单通道 LP p=3 & p=6 幅频畸变）
%
% 输出:
%   res - 实验2结果结构体，同时保存至 matlab_sim/results/exp2_clutter_suppression.mat (变量名 res)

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

    % 若 exp1 产物尚不存在，先生成（在设置 exp2 专属随机种子之前，保证完全解耦可复现）
    exp1_mat = fullfile(cfg.paths.results, 'exp1_echo_ddc.mat');
    if exist(exp1_mat, 'file')
        tmp = load(exp1_mat, 'res');
        res1 = tmp.res;
    else
        res1 = exp1_echo_ddc(cfg);
    end

    % 统一固定实验2子流随机种子
    rng(cfg.seed + 2);

    fs          = cfg.fs;
    N_long      = cfg.filt.N_long;       % 1024
    M_adapt     = cfg.filt.M_adapt;      % 8
    M_high      = cfg.filt.M_high;       % 16
    N_mc        = cfg.filt.N_mc_learn;   % 100
    nfft        = cfg.spec.nfft;         % 4096
    p_lp3       = cfg.filt.lp_order;     % 3（匹配 AR(3) 杂波阶数）
    p_lp6       = cfg.filt.lp_order_alt; % 6（过阶线性预测对照）
    freqs_true  = cfg.uav.freqs_hz;
    true_amps   = cfg.uav.amps;
    K_uav       = numel(freqs_true);

    % =========================================================================
    % Part A: 学习曲线 100 次集总平均 + 特征值稳定性校验 + 稳态性能统计
    % =========================================================================
    params_sd    = struct('mu', cfg.filt.sd_mu);
    params_lms   = struct('mu', cfg.filt.lms_mu);
    params_nlms  = struct('mu', cfg.filt.nlms_mu, 'eps', cfg.filt.nlms_eps);
    params_vss   = struct('alpha', cfg.filt.vss_alpha, 'gamma', cfg.filt.vss_gamma, ...
                          'mu_max', cfg.filt.vss_mu_max, 'mu_min', cfg.filt.vss_mu_min);
    params_leaky = struct('mu', cfg.filt.lms_mu, 'alpha', cfg.filt.leaky_alpha);
    params_w     = struct('reg', 0);

    mse_sd_sum    = zeros(1, N_long);
    mse_lms_sum   = zeros(1, N_long);
    mse_nlms_sum  = zeros(1, N_long);
    mse_vss_sum   = zeros(1, N_long);
    mse_leaky_sum = zeros(1, N_long);

    R_uu_sum = zeros(M_adapt, M_adapt);

    % 稳态统计窗口：末尾 256 点
    idx_ss = (N_long - 255) : N_long;
    % 用于 Part D 保幅统计的稳态 512 点窗口
    idx_512 = (N_long - 511) : N_long;
    n_512 = (idx_512 - 1).';
    E_tones = exp(1j * 2 * pi * (n_512 * (freqs_true / fs))); % 512 x 4

    alg_names = {'sd', 'lms', 'nlms', 'vss_lms', 'leaky_lms', 'wiener', 'mwf'};
    P_res_sum   = struct();
    P_cres_sum  = struct();
    J_ss_sum    = struct();
    div_count   = struct();
    for a = 1:numel(alg_names)
        nm = alg_names{a};
        P_res_sum.(nm)  = 0;
        P_cres_sum.(nm) = 0;
        J_ss_sum.(nm)   = 0;
        div_count.(nm)  = 0;
    end

    P_sig_ss_sum  = 0;
    P_clut_ss_sum = 0;
    P_sn_ss_sum   = 0;

    % 单通道 LP (p=3 & p=6) 稳态统计累加器
    P_lp3_sig_sum = 0; P_lp3_cn_sum = 0; P_lp3_err_sum = 0;
    P_lp6_sig_sum = 0; P_lp6_cn_sum = 0; P_lp6_err_sum = 0;
    w_lp3_sum = zeros(p_lp3, 1);
    w_lp6_sum = zeros(p_lp6, 1);

    % Part D 4 频相干幅度传递增益累加器（消除随机噪声方差，精确反映线性幅度增益）
    gain_mwf_coh_sum      = zeros(1, K_uav);
    gain_wiener_coh_sum   = zeros(1, K_uav);
    gain_nlms_coh_sum     = zeros(1, K_uav);
    gain_nlms_fx_coh_sum  = zeros(1, K_uav);
    gain_vss_coh_sum      = zeros(1, K_uav);
    gain_lp3_coh_sum      = zeros(1, K_uav);
    gain_lp6_coh_sum      = zeros(1, K_uav);

    for mc = 1:N_mc
        sig = gen_echo_signal(cfg, N_long, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
        u = sig.c_ref;
        d = sig.d_main;
        s = sig.s_bb;
        c = sig.c_main;
        v = sig.v_main;

        % 累加参考通道自相关矩阵以计算准确特征值
        U_m = build_snapshot_matrix(u, M_adapt);
        U_mv = U_m(:, M_adapt:N_long);
        R_uu_sum = R_uu_sum + (U_mv * U_mv') / size(U_mv, 2);

        % 7 种双通道滤波算法
        r_sd    = filter_wiener_lms(u, d, M_adapt, 'sd',        params_sd);
        r_lms   = filter_wiener_lms(u, d, M_adapt, 'lms',       params_lms);
        r_nlms  = filter_wiener_lms(u, d, M_adapt, 'nlms',      params_nlms);
        r_vss   = filter_wiener_lms(u, d, M_adapt, 'vss_lms',   params_vss);
        r_leaky = filter_wiener_lms(u, d, M_adapt, 'leaky_lms', params_leaky);
        r_wien  = filter_wiener_lms(u, d, M_adapt, 'wiener',    params_w);
        r_mwf   = filter_mwf('data', u, d, M_adapt, 4);

        % 2 种单通道 LP 白化滤波器 (p = 3 与 p = 6)
        r_lp3 = filter_wiener_lms(d, d, p_lp3, 'lp_whiten');
        r_lp6 = filter_wiener_lms(d, d, p_lp6, 'lp_whiten');
        w_lp3_sum = w_lp3_sum + r_lp3.w;
        w_lp6_sum = w_lp6_sum + r_lp6.w;

        % 累加瞬时学习曲线
        mse_sd_sum    = mse_sd_sum    + r_sd.mse;
        mse_lms_sum   = mse_lms_sum   + r_lms.mse;
        mse_nlms_sum  = mse_nlms_sum  + r_nlms.mse;
        mse_vss_sum   = mse_vss_sum   + r_vss.mse;
        mse_leaky_sum = mse_leaky_sum + r_leaky.mse;

        % 累加稳态基准功率
        s_ss = s(idx_ss);
        c_ss = c(idx_ss);
        v_ss = v(idx_ss);
        d_pwr_in = mean(abs(d(idx_ss)).^2);
        P_sig_ss_sum  = P_sig_ss_sum  + mean(abs(s_ss).^2);
        P_clut_ss_sum = P_clut_ss_sum + mean(abs(c_ss).^2);
        P_sn_ss_sum   = P_sn_ss_sum   + mean(abs(s_ss + v_ss).^2);

        e_cell = {r_sd.e, r_lms.e, r_nlms.e, r_vss.e, r_leaky.e, r_wien.e, r_mwf.e0};
        for a = 1:numel(alg_names)
            nm = alg_names{a};
            e_cur = e_cell{a};
            e_ss  = e_cur(idx_ss);
            j_val = mean(abs(e_ss).^2);
            if ~all(isfinite(e_cur)) || j_val > d_pwr_in
                div_count.(nm) = div_count.(nm) + 1;
            end
            J_ss_sum.(nm)   = J_ss_sum.(nm)   + j_val;
            P_res_sum.(nm)  = P_res_sum.(nm)  + mean(abs(e_ss - s_ss).^2);
            P_cres_sum.(nm) = P_cres_sum.(nm) + mean(abs(e_ss - s_ss - v_ss).^2);
        end

        % 单通道 LP 稳态 SINR 与目标畸变误差（分别作用于目标与杂波+噪声）
        b_lp3 = [1, -r_lp3.w'];
        s_lp3 = filter(b_lp3, 1, s);
        cn_lp3 = filter(b_lp3, 1, c + v);
        P_lp3_sig_sum = P_lp3_sig_sum + mean(abs(s_lp3(idx_ss)).^2);
        P_lp3_cn_sum  = P_lp3_cn_sum  + mean(abs(cn_lp3(idx_ss)).^2);
        P_lp3_err_sum = P_lp3_err_sum + mean(abs(r_lp3.e(idx_ss) - s_ss).^2);

        b_lp6 = [1, -r_lp6.w'];
        s_lp6 = filter(b_lp6, 1, s);
        cn_lp6 = filter(b_lp6, 1, c + v);
        P_lp6_sig_sum = P_lp6_sig_sum + mean(abs(s_lp6(idx_ss)).^2);
        P_lp6_cn_sum  = P_lp6_cn_sum  + mean(abs(cn_lp6(idx_ss)).^2);
        P_lp6_err_sum = P_lp6_err_sum + mean(abs(r_lp6.e(idx_ss) - s_ss).^2);

        % 4 频最小二乘幅度投影（相干去相，准确度量幅度传递比 |A_hat_k|/A_k）
        phase_ref = exp(-1j * sig.phases);
        % 另计算冻结稳态权重的 NLMS（前半段 1:512 收敛后的权向量固定作用于后半段 513:1024）
        w_nlms_half = r_nlms.w_hist(:, 512);
        e_nlms_fx_512 = d(idx_512) - w_nlms_half' * U_m(:, idx_512);

        c_mwf     = (E_tones \ r_mwf.e0(idx_512).').';
        c_wien    = (E_tones \ r_wien.e(idx_512).').';
        c_nlms    = (E_tones \ r_nlms.e(idx_512).').';
        c_nlms_fx = (E_tones \ e_nlms_fx_512.').';
        c_vss     = (E_tones \ r_vss.e(idx_512).').';
        c_lp3     = (E_tones \ r_lp3.e(idx_512).').';
        c_lp6     = (E_tones \ r_lp6.e(idx_512).').';
        gain_mwf_coh_sum     = gain_mwf_coh_sum     + (c_mwf     .* phase_ref) ./ true_amps;
        gain_wiener_coh_sum  = gain_wiener_coh_sum  + (c_wien    .* phase_ref) ./ true_amps;
        gain_nlms_coh_sum    = gain_nlms_coh_sum    + (c_nlms    .* phase_ref) ./ true_amps;
        gain_nlms_fx_coh_sum = gain_nlms_fx_coh_sum + (c_nlms_fx .* phase_ref) ./ true_amps;
        gain_vss_coh_sum     = gain_vss_coh_sum     + (c_vss     .* phase_ref) ./ true_amps;
        gain_lp3_coh_sum     = gain_lp3_coh_sum     + (c_lp3     .* phase_ref) ./ true_amps;
        gain_lp6_coh_sum     = gain_lp6_coh_sum     + (c_lp6     .* phase_ref) ./ true_amps;
    end

    % 特征值稳定性校验
    R_uu_ens = R_uu_sum / N_mc;
    R_uu_ens = 0.5 * (R_uu_ens + R_uu_ens'); % 保持严格厄米特对称
    eig_R = real(eig(R_uu_ens));
    lambda_max     = max(eig_R);
    lambda_min     = min(eig_R);
    tr_R           = real(trace(R_uu_ens));
    mu_upper_bound = 2 / lambda_max;
    mu_ms_bound    = 2 / (3 * tr_R);

    eigen_check.lambda_max      = lambda_max;
    eigen_check.lambda_min      = lambda_min;
    eigen_check.cond_R_adapt    = lambda_max / max(lambda_min, 1e-15);
    eigen_check.tr_R            = tr_R;
    eigen_check.mu_upper_bound  = mu_upper_bound;
    eigen_check.mu_ms_bound     = mu_ms_bound;
    eigen_check.sd_mu_used      = cfg.filt.sd_mu;
    eigen_check.lms_mu_used     = cfg.filt.lms_mu;
    eigen_check.vss_mu_max_used = cfg.filt.vss_mu_max;
    eigen_check.div_count       = div_count;

    % 汇总 Part A 学习曲线与稳态指标
    learn.n_axis             = 1:N_long;
    learn.mse_sd_db          = 10 * log10(max(mse_sd_sum    / N_mc, 1e-15));
    learn.mse_lms_db         = 10 * log10(max(mse_lms_sum   / N_mc, 1e-15));
    learn.mse_nlms_db        = 10 * log10(max(mse_nlms_sum  / N_mc, 1e-15));
    learn.mse_vss_db         = 10 * log10(max(mse_vss_sum   / N_mc, 1e-15));
    learn.mse_leaky_db       = 10 * log10(max(mse_leaky_sum / N_mc, 1e-15));
    learn.floor_wiener_db    = 10 * log10(max(J_ss_sum.wiener / N_mc, 1e-15));
    learn.floor_mwf_db       = 10 * log10(max(J_ss_sum.mwf    / N_mc, 1e-15));
    learn.floor_sig_noise_db = 10 * log10(max(P_sn_ss_sum     / N_mc, 1e-15));

    ss_sinr_db    = struct();
    ss_crr_db     = struct();
    ss_mse_db     = struct();
    misadjustment = struct();
    J_wien_ss = J_ss_sum.wiener / N_mc;
    for a = 1:numel(alg_names)
        nm = alg_names{a};
        ss_sinr_db.(nm)    = 10 * log10(P_sig_ss_sum  / max(P_res_sum.(nm),  1e-15));
        ss_crr_db.(nm)     = 10 * log10(P_clut_ss_sum / max(P_cres_sum.(nm), 1e-15));
        ss_mse_db.(nm)     = 10 * log10(max(J_ss_sum.(nm) / N_mc, 1e-15));
        misadjustment.(nm) = (J_ss_sum.(nm) / N_mc - J_wien_ss) / max(J_wien_ss, 1e-15);
    end
    ss_sinr_db.lp3 = 10 * log10(P_lp3_sig_sum / max(P_lp3_cn_sum, 1e-15));
    ss_sinr_db.lp6 = 10 * log10(P_lp6_sig_sum / max(P_lp6_cn_sum, 1e-15));
    ss_sinr_db.lp3_fidelity = 10 * log10(P_sig_ss_sum / max(P_lp3_err_sum, 1e-15));
    ss_sinr_db.lp6_fidelity = 10 * log10(P_sig_ss_sum / max(P_lp6_err_sum, 1e-15));

    learn.ss_sinr_db    = ss_sinr_db;
    learn.ss_crr_db     = ss_crr_db;
    learn.ss_mse_db     = ss_mse_db;
    learn.misadjustment = misadjustment;

    % =========================================================================
    % Part B: 端到端单次链路滤除（承接 exp1 → 交付 exp3）
    % =========================================================================
    u_bb_main = res1.u_bb_main;
    u_bb_ref  = res1.u_bb_ref;
    s_bb_true = res1.s_bb_true;

    e2e_nlms   = filter_wiener_lms(u_bb_ref,  u_bb_main, M_adapt, 'nlms',      params_nlms);
    e2e_mwf    = filter_mwf('data', u_bb_ref, u_bb_main, M_adapt, 4);
    e2e_wiener = filter_wiener_lms(u_bb_ref,  u_bb_main, M_adapt, 'wiener',    params_w);
    e2e_lp6    = filter_wiener_lms(u_bb_main, u_bb_main, p_lp6,   'lp_whiten');
    e2e_lp3    = filter_wiener_lms(u_bb_main, u_bb_main, p_lp3,   'lp_whiten');

    e_mwf_full    = e2e_mwf.e0;
    e_nlms_full   = e2e_nlms.e;
    e_wiener_full = e2e_wiener.e;
    e_lp6_full    = e2e_lp6.e;
    e_lp3_full    = e2e_lp3.e;

    f_hz = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    psd_raw_db      = calc_hamming_psd_db(u_bb_main(idx_512),     nfft);
    psd_nlms_db     = calc_hamming_psd_db(e_nlms_full(idx_512),   nfft);
    psd_mwf_db      = calc_hamming_psd_db(e_mwf_full(idx_512),    nfft);
    psd_lp_db       = calc_hamming_psd_db(e_lp6_full(idx_512),    nfft);
    psd_lp3_db      = calc_hamming_psd_db(e_lp3_full(idx_512),    nfft);
    psd_true_sig_db = calc_hamming_psd_db(s_bb_true(idx_512),     nfft);

    % 端到端实测干扰抑制比与输出 SINR（稳态后 512 点）
    P_s_e2e   = mean(abs(s_bb_true(idx_512)).^2);
    P_raw_err = mean(abs(u_bb_main(idx_512)   - s_bb_true(idx_512)).^2);
    P_mwf_err = mean(abs(e_mwf_full(idx_512)  - s_bb_true(idx_512)).^2);
    P_nlms_err = mean(abs(e_nlms_full(idx_512) - s_bb_true(idx_512)).^2);

    e2e.f_hz            = f_hz;
    e2e.psd_raw_db      = psd_raw_db;
    e2e.psd_nlms_db     = psd_nlms_db;
    e2e.psd_mwf_db      = psd_mwf_db;
    e2e.psd_lp_db       = psd_lp_db;
    e2e.psd_lp3_db      = psd_lp3_db;
    e2e.psd_true_sig_db = psd_true_sig_db;

    % 截取末尾 64 点稳态输出交付 exp3
    e2e.x_short_filt   = e_mwf_full(end - 63 : end);
    e2e.x_short_raw    = u_bb_main(end - 63 : end);
    e2e.s_short_true   = s_bb_true(end - 63 : end);
    e2e.x_short_lp     = e_lp6_full(end - 63 : end);
    e2e.x_short_lp3    = e_lp3_full(end - 63 : end);
    e2e.x_short_nlms   = e_nlms_full(end - 63 : end);
    e2e.x_short_wiener = e_wiener_full(end - 63 : end);

    e2e.e_mwf_full    = e_mwf_full;
    e2e.e_nlms_full   = e_nlms_full;
    e2e.e_wiener_full = e_wiener_full;
    e2e.e_lp6_full    = e_lp6_full;
    e2e.e_lp3_full    = e_lp3_full;

    e2e.sinr_raw_db  = 10 * log10(P_s_e2e / max(P_raw_err,  1e-15));
    e2e.sinr_mwf_db  = 10 * log10(P_s_e2e / max(P_mwf_err,  1e-15));
    e2e.sinr_nlms_db = 10 * log10(P_s_e2e / max(P_nlms_err, 1e-15));
    e2e.sinr_gain_mwf_db  = e2e.sinr_mwf_db  - e2e.sinr_raw_db;
    e2e.sinr_gain_nlms_db = e2e.sinr_nlms_db - e2e.sinr_raw_db;

    % =========================================================================
    % Part C: 小样本训练 + 独立测试集(N_test=2000)评估 MWF vs 全秩维纳 vs LP vs Oracle
    % =========================================================================
    N_list  = cfg.filt.N_small_list; % [20, 28, 40, 64, 128]
    L_list  = N_list - M_high + 1;   % [5, 13, 25, 49, 113]
    D_list  = 1:M_high;              % 1:16
    nN      = numel(N_list);
    nD      = numel(D_list);
    N_guard = 64;                    % 隔离保护带（确保训练集与独立测试集解相关）
    N_test  = 2000;                  % 独立测试集长度
    N_oracle_tr = 4096;              % Oracle 维纳大样本训练集长度
    N_tot_ss = max(N_list) + N_guard + N_test;

    sinr_mwf_trials     = zeros(nN, nD, N_mc);
    mse_mwf_trials      = zeros(nN, nD, N_mc);
    tr_mse_mwf_trials   = zeros(nN, nD, N_mc);

    sinr_wien_trials     = zeros(nN, N_mc);
    mse_wien_trials      = zeros(nN, N_mc);
    tr_mse_wien_trials   = zeros(nN, N_mc);
    sinr_wien_reg_trials = zeros(nN, N_mc);
    mse_wien_reg_trials  = zeros(nN, N_mc);
    cond_R_trials        = zeros(nN, N_mc);
    rank_R_trials        = zeros(nN, N_mc);

    sinr_lp6_trials     = zeros(nN, N_mc);
    mse_tgt_lp6_trials  = zeros(nN, N_mc);
    sinr_lp3_trials     = zeros(nN, N_mc);
    mse_tgt_lp3_trials  = zeros(nN, N_mc);

    sinr_oracle_trials  = zeros(1, N_mc);

    idx_te_start = max(N_list) + N_guard + 1;
    idx_te       = idx_te_start : N_tot_ss;
    idx_te_v     = M_high : N_test;

    % 局部记录/关闭秩亏维纳极少数近奇异矩阵告警，计算完立刻恢复
    w_state_sing  = warning('query', 'MATLAB:singularMatrix');
    w_state_nsing = warning('query', 'MATLAB:nearlySingularMatrix');
    w_state_ill   = warning('query', 'MATLAB:illConditionedMatrix');

    for mc = 1:N_mc
        % 1. 生成连续平稳序列 [训练段 | 64点隔离保护带 | 2000点独立测试段]
        sig_ss = gen_echo_signal(cfg, N_tot_ss, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
        u_te = sig_ss.c_ref(idx_te);
        d_te = sig_ss.d_main(idx_te);
        s_te = sig_ss.s_bb(idx_te);
        c_te = sig_ss.c_main(idx_te);
        v_te = sig_ss.v_main(idx_te);

        U_te_full = build_snapshot_matrix(u_te, M_high);
        U_te_v = U_te_full(:, idx_te_v);
        d_te_v = d_te(idx_te_v);
        s_te_v = s_te(idx_te_v);
        P_s_te = mean(abs(s_te_v).^2);

        for iN = 1:nN
            Ns = N_list(iN);
            Ls = L_list(iN);
            u_tr = sig_ss.c_ref(1:Ns);
            d_tr = sig_ss.d_main(1:Ns);

            % ---- C.1 样本自相关矩阵条件数与秩 + 常规全秩维纳 (reg=0 教科书直接求逆) & 微正则维纳对照 ----
            U_tr_full = build_snapshot_matrix(u_tr, M_high);
            U_tr_v = U_tr_full(:, M_high:Ns);
            R_tr = (U_tr_v * U_tr_v') / Ls;
            cond_R_trials(iN, mc) = cond(R_tr);
            rank_R_trials(iN, mc) = rank(R_tr);

            % 常规样本维纳 (reg=0) 如实暴露 L < M 秩亏求逆崩溃与训练过拟合假象；局部关闭奇异告警并立即恢复
            reg_w = 1e-10 * real(trace(R_tr)) / M_high;
            [lw_msg, lw_id] = lastwarn;
            warning('off', 'MATLAB:singularMatrix');
            warning('off', 'MATLAB:nearlySingularMatrix');
            warning('off', 'MATLAB:illConditionedMatrix');
            r_w     = filter_wiener_lms(u_tr, d_tr, M_high, 'wiener', struct('reg', 0));
            r_w_reg = filter_wiener_lms(u_tr, d_tr, M_high, 'wiener', struct('reg', reg_w));
            warning(w_state_sing.state,  'MATLAB:singularMatrix');
            warning(w_state_nsing.state, 'MATLAB:nearlySingularMatrix');
            warning(w_state_ill.state,   'MATLAB:illConditionedMatrix');
            lastwarn(lw_msg, lw_id);

            % 极端奇异产生非有限值时的兜底防护（正常秩亏由 MATLAB \ 返回大范数有限解）
            if ~all(isfinite(r_w.w))
                r_w = r_w_reg;
            end

            tr_mse_wien_trials(iN, mc) = mean(abs(r_w.e(M_high:Ns)).^2);

            e_w_te = d_te_v - r_w.w' * U_te_v;
            mse_wien_trials(iN, mc)  = mean(abs(e_w_te).^2);
            err_w_te                 = mean(abs(e_w_te - s_te_v).^2);
            sinr_wien_trials(iN, mc) = 10 * log10(P_s_te / max(err_w_te, 1e-15));

            e_wr_te = d_te_v - r_w_reg.w' * U_te_v;
            mse_wien_reg_trials(iN, mc)  = mean(abs(e_wr_te).^2);
            err_wr_te                    = mean(abs(e_wr_te - s_te_v).^2);
            sinr_wien_reg_trials(iN, mc) = 10 * log10(P_s_te / max(err_wr_te, 1e-15));

            % ---- C.2 多级维纳滤波 MWF（算法 4.3，全程免求逆，扫描 D = 1..16） ----
            for iD = 1:nD
                D_cur = D_list(iD);
                r_m = filter_mwf('data', u_tr, d_tr, M_high, D_cur);
                tr_mse_mwf_trials(iN, iD, mc) = r_m.J_min;

                e_m_te = d_te_v - r_m.w_equiv' * U_te_v;
                mse_mwf_trials(iN, iD, mc)  = mean(abs(e_m_te).^2);
                err_m_te                    = mean(abs(e_m_te - s_te_v).^2);
                sinr_mwf_trials(iN, iD, mc) = 10 * log10(P_s_te / max(err_m_te, 1e-15));
            end

            % ---- C.3 单通道 LP 白化（p=6 与 p=3，分别作用 s_te 与 c_te+v_te） ----
            r_lp6_s = filter_wiener_lms(d_tr, d_tr, p_lp6, 'lp_whiten');
            b_lp6_s = [1, -r_lp6_s.w'];
            s_te_lp6  = filter(b_lp6_s, 1, s_te);
            cn_te_lp6 = filter(b_lp6_s, 1, c_te + v_te);
            e_te_lp6  = s_te_lp6 + cn_te_lp6;
            sinr_lp6_trials(iN, mc)    = 10 * log10(mean(abs(s_te_lp6(idx_te_v)).^2) / ...
                                                    max(mean(abs(cn_te_lp6(idx_te_v)).^2), 1e-15));
            mse_tgt_lp6_trials(iN, mc) = mean(abs(e_te_lp6(idx_te_v) - s_te_v).^2);

            r_lp3_s = filter_wiener_lms(d_tr, d_tr, p_lp3, 'lp_whiten');
            b_lp3_s = [1, -r_lp3_s.w'];
            s_te_lp3  = filter(b_lp3_s, 1, s_te);
            cn_te_lp3 = filter(b_lp3_s, 1, c_te + v_te);
            e_te_lp3  = s_te_lp3 + cn_te_lp3;
            sinr_lp3_trials(iN, mc)    = 10 * log10(mean(abs(s_te_lp3(idx_te_v)).^2) / ...
                                                    max(mean(abs(cn_te_lp3(idx_te_v)).^2), 1e-15));
            mse_tgt_lp3_trials(iN, mc) = mean(abs(e_te_lp3(idx_te_v) - s_te_v).^2);
        end

        % ---- C.4 Oracle 维纳上界（N_oracle = 4096 训练 → 独立测试集评估） ----
        sig_ora = gen_echo_signal(cfg, N_oracle_tr, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
        r_ora = filter_wiener_lms(sig_ora.c_ref, sig_ora.d_main, M_high, 'wiener', struct('reg', 0));
        e_ora_te = d_te_v - r_ora.w' * U_te_v;
        err_ora_te = mean(abs(e_ora_te - s_te_v).^2);
        sinr_oracle_trials(mc) = 10 * log10(P_s_te / max(err_ora_te, 1e-15));
    end

    % 统计汇总（SINR 采用 100 次试验平均 dB，MSE 采用平均线性 MSE 转 dB）
    sinr_mwf_db        = mean(sinr_mwf_trials, 3);                      % 5 x 16
    mse_mwf_db         = 10 * log10(max(mean(mse_mwf_trials, 3), 1e-15)); % 5 x 16
    train_mse_mwf_db   = 10 * log10(max(mean(tr_mse_mwf_trials, 3), 1e-15)); % 5 x 16

    sinr_wiener_db      = mean(sinr_wien_trials, 2);                     % 5 x 1 (reg=0 常规维纳)
    mse_wiener_db       = mean(10 * log10(max(mse_wien_trials, 1e-15)), 2); % 5 x 1 (对数域稳健平均)
    train_mse_wiener_db = 10 * log10(max(mean(tr_mse_wien_trials, 2), 1e-30)); % 5 x 1
    sinr_wiener_reg_db  = mean(sinr_wien_reg_trials, 2);                 % 5 x 1 (微正则 SMI 对照)
    mse_wiener_reg_db   = 10 * log10(max(mean(mse_wien_reg_trials, 2), 1e-15)); % 5 x 1

    sinr_lp_db         = mean(sinr_lp6_trials, 2);                      % 5 x 1 (p = 6)
    sinr_lp3_db        = mean(sinr_lp3_trials, 2);                      % 5 x 1 (p = 3)
    mse_target_lp_db   = 10 * log10(max(mean(mse_tgt_lp6_trials, 2), 1e-15)); % 5 x 1
    mse_target_lp3_db  = 10 * log10(max(mean(mse_tgt_lp3_trials, 2), 1e-15)); % 5 x 1

    sinr_oracle_db     = mean(sinr_oracle_trials);                      % 标量
    cond_R_median      = median(cond_R_trials, 2);                      % 5 x 1
    rank_R_median      = median(rank_R_trials, 2);                      % 5 x 1

    [best_sinr_mwf, best_D_idx] = max(sinr_mwf_db, [], 2);
    best_D_per_N = D_list(best_D_idx).';                                % 5 x 1
    mwf_gain_over_wiener_db = best_sinr_mwf - sinr_wiener_db;           % 5 x 1

    small_sample.M_high                  = M_high;
    small_sample.N_list                  = N_list;
    small_sample.L_list                  = L_list;
    small_sample.D_list                  = D_list;
    small_sample.N_test                  = N_test;
    small_sample.N_guard                 = N_guard;
    small_sample.sinr_mwf_db             = sinr_mwf_db;
    small_sample.mse_mwf_db              = mse_mwf_db;
    small_sample.sinr_wiener_db          = sinr_wiener_db;
    small_sample.mse_wiener_db           = mse_wiener_db;
    small_sample.sinr_wiener_reg_db      = sinr_wiener_reg_db;
    small_sample.mse_wiener_reg_db       = mse_wiener_reg_db;
    small_sample.sinr_lp_db              = sinr_lp_db;
    small_sample.sinr_lp3_db             = sinr_lp3_db;
    small_sample.mse_target_lp_db        = mse_target_lp_db;
    small_sample.mse_target_lp3_db       = mse_target_lp3_db;
    small_sample.sinr_oracle_db          = sinr_oracle_db;
    small_sample.cond_R_median           = cond_R_median;
    small_sample.rank_R_median           = rank_R_median;
    small_sample.is_rank_deficient       = (L_list(:) < M_high);
    small_sample.best_D_per_N            = best_D_per_N;
    small_sample.best_sinr_mwf_db        = best_sinr_mwf;
    small_sample.mwf_gain_over_wiener_db = mwf_gain_over_wiener_db;
    small_sample.train_mse_wiener_db     = train_mse_wiener_db;
    small_sample.train_mse_mwf_db        = train_mse_mwf_db;

    % =========================================================================
    % Part D: 目标保幅定量对比（双通道 MWF/NLMS vs 单通道 LP 白化 p=6 & p=3）
    % =========================================================================
    f_resp_hz = f_hz; % 1 x 4096

    w_lp6_mean = w_lp6_sum / N_mc;
    b_lp6_mean = [1, -w_lp6_mean'];
    H_lp_mag   = abs(fftshift(fft(b_lp6_mean, nfft)));

    w_lp3_mean = w_lp3_sum / N_mc;
    b_lp3_mean = [1, -w_lp3_mean'];
    H_lp3_mag  = abs(fftshift(fft(b_lp3_mean, nfft)));

    gain_lp_analytic  = zeros(1, K_uav);
    gain_lp3_analytic = zeros(1, K_uav);
    for k = 1:K_uav
        fk = freqs_true(k);
        gain_lp_analytic(k)  = abs(sum(b_lp6_mean .* exp(-1j * 2 * pi * (fk / fs) * (0:p_lp6))));
        gain_lp3_analytic(k) = abs(sum(b_lp3_mean .* exp(-1j * 2 * pi * (fk / fs) * (0:p_lp3))));
    end

    gain_mwf         = abs(gain_mwf_coh_sum     / N_mc);
    gain_wiener      = abs(gain_wiener_coh_sum  / N_mc);
    gain_nlms        = abs(gain_nlms_coh_sum    / N_mc);
    gain_nlms_frozen = abs(gain_nlms_fx_coh_sum / N_mc);
    gain_vss         = abs(gain_vss_coh_sum     / N_mc);
    gain_lp_emp      = abs(gain_lp6_coh_sum     / N_mc);
    gain_lp3_emp     = abs(gain_lp3_coh_sum     / N_mc);

    distort_lp_db   = 20 * log10(max(gain_lp_analytic,  1e-15));
    distort_lp3_db  = 20 * log10(max(gain_lp3_analytic, 1e-15));
    distort_mwf_db  = 20 * log10(max(gain_mwf,          1e-15));
    distort_nlms_db = 20 * log10(max(gain_nlms,         1e-15));

    amp_preserve.freqs_hz          = freqs_true;
    amp_preserve.true_amps         = true_amps;
    amp_preserve.f_resp_hz         = f_resp_hz;
    amp_preserve.lp_order_primary  = p_lp6;
    amp_preserve.lp_order_ar3      = p_lp3;
    amp_preserve.H_lp_mag          = H_lp_mag;
    amp_preserve.H_lp3_mag         = H_lp3_mag;
    amp_preserve.gain_mwf          = gain_mwf;
    amp_preserve.gain_wiener       = gain_wiener;
    amp_preserve.gain_nlms         = gain_nlms;
    amp_preserve.gain_nlms_frozen  = gain_nlms_frozen;
    amp_preserve.gain_vss          = gain_vss;
    amp_preserve.gain_lp_analytic  = gain_lp_analytic;
    amp_preserve.gain_lp_emp       = gain_lp_emp;
    amp_preserve.distort_lp_db     = distort_lp_db;
    amp_preserve.gain_lp3_analytic = gain_lp3_analytic;
    amp_preserve.gain_lp3_emp      = gain_lp3_emp;
    amp_preserve.distort_lp3_db    = distort_lp3_db;
    amp_preserve.distort_mwf_db    = distort_mwf_db;
    amp_preserve.distort_nlms_db   = distort_nlms_db;

    % -------------------- 打包冻结 Schema 并落盘 --------------------
    res.eigen_check  = eigen_check;
    res.learn        = learn;
    res.e2e          = e2e;
    res.small_sample = small_sample;
    res.amp_preserve = amp_preserve;

    save_path = fullfile(cfg.paths.results, 'exp2_clutter_suppression.mat');
    save(save_path, 'res');

    % 打印核心验收摘要
    fprintf('[EXP2] 完成并保存: %s\n', save_path);
    fprintf('       特征值校验: lambda_max = %.2f, tr(R) = %.2f, 2/lambda_max = %.3e (lms_mu=%.2e, vss_max=%.2e)\n', ...
        lambda_max, tr_R, mu_upper_bound, cfg.filt.lms_mu, cfg.filt.vss_mu_max);
    fprintf('       发散次数 (100次MC): SD=%d, LMS=%d, NLMS=%d, VSS=%d, Leaky=%d\n', ...
        div_count.sd, div_count.lms, div_count.nlms, div_count.vss_lms, div_count.leaky_lms);
    fprintf('       稳态 CRR (dB): MWF=%.2f, Wiener=%.2f, NLMS=%.2f, VSS=%.2f, LMS=%.2f, SD=%.2f, Leaky=%.2f\n', ...
        ss_crr_db.mwf, ss_crr_db.wiener, ss_crr_db.nlms, ss_crr_db.vss_lms, ss_crr_db.lms, ss_crr_db.sd, ss_crr_db.leaky_lms);
    fprintf('       稳态 SINR (dB): MWF=%.2f, Wiener=%.2f, NLMS=%.2f, VSS=%.2f, LMS=%.2f, LP3=%.2f, LP6=%.2f\n', ...
        ss_sinr_db.mwf, ss_sinr_db.wiener, ss_sinr_db.nlms, ss_sinr_db.vss_lms, ss_sinr_db.lms, ss_sinr_db.lp3, ss_sinr_db.lp6);
    fprintf('       端到端(exp1->exp2) SINR: 滤波前=%.2f dB -> MWF=%.2f dB (增益+%.2f dB), NLMS=%.2f dB (增益+%.2f dB)\n', ...
        e2e.sinr_raw_db, e2e.sinr_mwf_db, e2e.sinr_gain_mwf_db, e2e.sinr_nlms_db, e2e.sinr_gain_nlms_db);
    fprintf('       小样本独立测试集(N_test=%d, Oracle=%.2f dB):\n', N_test, sinr_oracle_db);
    for iN = 1:nN
        fprintf('         N=%3d (L=%3d, rank=%2.0f, cond=%.2e): MWF最优(D=%2d)=%6.2f dB vs Wiener(reg=0)=%6.2f dB (增益 %+6.2f dB) | W_reg=%6.2f dB | 训练MSE_W=%7.2f dB\n', ...
            N_list(iN), L_list(iN), rank_R_median(iN), cond_R_median(iN), best_D_per_N(iN), best_sinr_mwf(iN), ...
            sinr_wiener_db(iN), mwf_gain_over_wiener_db(iN), sinr_wiener_reg_db(iN), train_mse_wiener_db(iN));
    end
    fprintf('       保幅比 [40, 180, 191, -100 Hz]:\n');
    fprintf('         MWF       : [%.3f, %.3f, %.3f, %.3f]\n', gain_mwf);
    fprintf('         NLMS(稳态): [%.3f, %.3f, %.3f, %.3f] | NLMS(在线): [%.3f, %.3f, %.3f, %.3f]\n', gain_nlms_frozen, gain_nlms);
    fprintf('         LP(3)     : [%.3f, %.3f, %.3f, %.3f] (畸变 [%.1f, %.1f, %.1f, %.1f] dB)\n', gain_lp3_analytic, distort_lp3_db);
    fprintf('         LP(6)     : [%.3f, %.3f, %.3f, %.3f] (畸变 [%.1f, %.1f, %.1f, %.1f] dB)\n', gain_lp_analytic,  distort_lp_db);
end

% ======================== 内部纯手写辅助函数 ========================

function U = build_snapshot_matrix(u, M)
% BUILD_SNAPSHOT_MATRIX 构造因果零填充数据快照矩阵 U (M x N)
    u = u(:).';
    N = numel(u);
    U = zeros(M, N);
    for k = 1:M
        U(k, k:N) = u(1 : N - k + 1);
    end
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
