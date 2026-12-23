function out = exp4_mc_stats(cfg)
% EXP4_MC_STATS 实验4：300次重复随机实验统计与失效边界分析（第2、3章）
% 涵盖四大核心内容：
%   1) SNR 扫描 (-5:3:25 dB, N=64, M=16, 300次MC)：AIC vs MDL 源数估计（正确/过估/欠估）
%      及 MUSIC / Root-MUSIC / TLS-ESPRIT / AR(16) 近邻双频 [180,191] Hz 与全4频 RMSE、
%      分辨概率 P_res 与 300次随机相位均方平均 CRLB；
%   2) 观测长度 N 扫描 ([32,48,64,96,128], SNR=12 dB, M_eff=min(16,floor(N/3)), 300次MC)；
%   3) 源数错估畸变示例（SNR=15 dB, N=64 下 K_hat = 2/4/7 对 MUSIC 伪谱的破坏）；
%   4) 全链路滤波校验（25 dB AR 杂波 + MWF(D=4) → MDL + Root-MUSIC/TLS-ESPRIT，SNR=[6,12,18] dB）。
% 输出:
%   matlab_sim/results/exp4_mc_stats.mat (结构变量 res)

    exp_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(exp_dir);
    addpath(root_dir, fullfile(root_dir, 'src'), exp_dir);

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end
    rng(cfg.seed + 4);

    N_trials = cfg.mc.N_trials;             % 300
    snr_list = cfg.mc.snr_db_list(:).';     % -5:3:25 (1x11)
    N_list = cfg.mc.N_list(:).';            % [32, 48, 64, 96, 128] (1x5)
    M_eff_N_list = min(cfg.spec.M_sub, floor(N_list / 3)); % [10, 16, 16, 16, 16]
    snr_fixed_db = cfg.mc.snr_fixed_db;     % 12
    fs = cfg.fs;
    nfft = cfg.spec.nfft;
    ar_order = cfg.spec.ar_order;
    freqs_true = cfg.uav.freqs_hz(:).';     % [40, 180, 191, -100]
    amps_true  = cfg.uav.amps(:).';         % [1.00, 0.75, 0.65, 0.55]
    K = cfg.uav.K;
    P_s = sum(amps_true.^2);
    pair_idx = [2, 3];                      % 对应近邻双频 [180, 191] Hz
    res_tol_hz = 0.5 * abs(cfg.mc.target_pair_hz(2) - cfg.mc.target_pair_hz(1)); % 5.5 Hz
    fb_sub = true;
    music_grid_floor_hz = (fs / nfft) / sqrt(12); % ~0.0705 Hz
    perm_mat = perms(1:K);                  % 24 x 4 预计算，向量化 1-to-1 配对

    % -------------------- 1. SNR 扫描（N=64, M=16, 300次 MC） --------------------
    N_base = cfg.spec.N_short;
    M_base = cfg.spec.M_sub;
    n_snr = numel(snr_list);
    snr_sweep = init_sweep_struct(n_snr);

    for i_s = 1:n_snr
        snr_db = snr_list(i_s);
        st = run_mc_point(N_trials, N_base, M_base, snr_db, freqs_true, amps_true, ...
            P_s, fs, nfft, ar_order, fb_sub, perm_mat, pair_idx, res_tol_hz);
        snr_sweep = assign_sweep_point(snr_sweep, i_s, st);
    end

    % -------------------- 2. 观测长度 N 扫描（SNR=12 dB, 300次 MC） --------------------
    n_N = numel(N_list);
    n_sweep = init_sweep_struct(n_N);

    for i_n = 1:n_N
        N_cur = N_list(i_n);
        M_cur = M_eff_N_list(i_n);
        st = run_mc_point(N_trials, N_cur, M_cur, snr_fixed_db, freqs_true, amps_true, ...
            P_s, fs, nfft, ar_order, fb_sub, perm_mat, pair_idx, res_tol_hz);
        n_sweep = assign_sweep_point(n_sweep, i_n, st);
    end

    % -------------------- 3. 源数错估对 MUSIC 伪谱的畸变示例（SNR=15 dB, N=64） --------------------
    % 选取一个 K=4 时 4 峰清晰分辨且 MDL 准确的典型样本，展示 K_hat=2（欠估合并/漏检）vs K_hat=4（准确）vs K_hat=7（过估伪峰）
    sigma2_demo = P_s / 10^(cfg.clutter.snr_db_default / 10);
    n_vec_demo = 0:(N_base - 1);
    x_demo = [];
    for attempt = 1:30
        phases_d = 2 * pi * rand(1, K);
        s_d = amps_true * exp(1j * (2 * pi * (freqs_true(:) / fs) * n_vec_demo + phases_d(:)));
        v_d = sqrt(sigma2_demo / 2) * (randn(1, N_base) + 1j * randn(1, N_base));
        x_cand = s_d + v_d;
        sub_cand = freq_subspace(x_cand, M_base, 4, fs, nfft, fb_sub);
        en_cand = est_source_num(sub_cand.R_hat, N_base - M_base + 1);
        d_cand = match_err_circ(sub_cand.f_music_hz, freqs_true, fs, perm_mat);
        if en_cand.K_mdl == 4 && all(d_cand < 3.0)
            x_demo = x_cand;
            break;
        end
    end
    if isempty(x_demo)
        x_demo = x_cand;
    end

    sub_k2 = freq_subspace(x_demo, M_base, 2, fs, nfft, fb_sub);
    sub_k4 = freq_subspace(x_demo, M_base, 4, fs, nfft, fb_sub);
    sub_k7 = freq_subspace(x_demo, M_base, 7, fs, nfft, fb_sub);
    en_demo = est_source_num(sub_k4.R_hat, N_base - M_base + 1);

    order_mismatch = struct();
    order_mismatch.f_hz          = sub_k4.f_hz;
    order_mismatch.K_list        = [2, 4, 7];
    order_mismatch.P_music_K2_db = to_norm_db(sub_k2.P_music);
    order_mismatch.P_music_K4_db = to_norm_db(sub_k4.P_music);
    order_mismatch.P_music_K7_db = to_norm_db(sub_k7.P_music);
    order_mismatch.freqs_true    = freqs_true;
    order_mismatch.K_aic_sample  = en_demo.K_aic;
    order_mismatch.K_mdl_sample  = en_demo.K_mdl;

    % -------------------- 4. 经 MWF(D=4) 滤波后的端到端全链路校验 --------------------
    snr_pts = [6, 12, 18];
    N_trials_fc = 100;
    N_chain_fc = cfg.filt.N_long; % 在 1024 点上用 MWF(M=8, D=4) 抑制 25 dB AR 杂波，再截末尾 64 点做高分辨
    n_fc = numel(snr_pts);

    fc_mdl_acc       = zeros(1, n_fc);
    fc_aic_acc       = zeros(1, n_fc);
    fc_rmse_rm       = zeros(1, n_fc);
    fc_rmse_es       = zeros(1, n_fc);
    fc_pres_rm       = zeros(1, n_fc);
    fc_pres_es       = zeros(1, n_fc);
    fc_crlb_pair     = zeros(1, n_fc);
    fc_eff_sinr_db   = zeros(1, n_fc);

    for i_f = 1:n_fc
        snr_db = snr_pts(i_f);
        mdl_cnt = 0;
        aic_cnt = 0;
        err_rm_sq = zeros(N_trials_fc, 2);
        err_es_sq = zeros(N_trials_fc, 2);
        res_rm_cnt = 0;
        res_es_cnt = 0;
        crlb_var_pair = zeros(N_trials_fc, 2);
        sinr_acc = zeros(N_trials_fc, 1);

        for t = 1:N_trials_fc
            sig_fc = gen_echo_signal(cfg, N_chain_fc, 'uav', cfg.clutter.csr_db, snr_db);
            mwf_fc = filter_mwf('data', sig_fc.c_ref, sig_fc.d_main, cfg.filt.M_adapt, 4);
            x_seg = mwf_fc.e0(end - N_base + 1 : end);
            s_seg = sig_fc.s_bb(end - N_base + 1 : end);
            sinr_acc(t) = 10 * log10(mean(abs(s_seg).^2) / max(mean(abs(x_seg - s_seg).^2), 1e-15));

            % 用截取段真实起始相位计算严格同口径白噪声 CRLB
            n_start = N_chain_fc - N_base;
            phases_seg = mod(sig_fc.phases + 2 * pi * (freqs_true / fs) * n_start, 2 * pi);
            [~, cv_t] = calc_error_bound(freqs_true, amps_true, phases_seg, sig_fc.sigma2_v, N_base, fs);
            crlb_var_pair(t, :) = cv_t(pair_idx);

            % 高分辨频估与源数估计（无需 4096 点 MUSIC 扫描以提速）
            sub_fc = freq_subspace(x_seg, M_base, K, fs, 512, fb_sub);
            en_fc = est_source_num(sub_fc.R_hat, N_base - M_base + 1);
            mdl_cnt = mdl_cnt + (en_fc.K_mdl == K);
            aic_cnt = aic_cnt + (en_fc.K_aic == K);

            d_rm = match_err_circ(sub_fc.f_rootmusic_hz, freqs_true, fs, perm_mat);
            d_es = match_err_circ(sub_fc.f_esprit_hz, freqs_true, fs, perm_mat);
            err_rm_sq(t, :) = d_rm(pair_idx).^2;
            err_es_sq(t, :) = d_es(pair_idx).^2;
            res_rm_cnt = res_rm_cnt + all(d_rm(pair_idx) < res_tol_hz);
            res_es_cnt = res_es_cnt + all(d_es(pair_idx) < res_tol_hz);
        end

        fc_mdl_acc(i_f)     = 100 * mdl_cnt / N_trials_fc;
        fc_aic_acc(i_f)     = 100 * aic_cnt / N_trials_fc;
        fc_rmse_rm(i_f)     = sqrt(mean(err_rm_sq, 'all'));
        fc_rmse_es(i_f)     = sqrt(mean(err_es_sq, 'all'));
        fc_pres_rm(i_f)     = 100 * res_rm_cnt / N_trials_fc;
        fc_pres_es(i_f)     = 100 * res_es_cnt / N_trials_fc;
        fc_crlb_pair(i_f)   = sqrt(mean(crlb_var_pair, 'all'));
        fc_eff_sinr_db(i_f) = mean(sinr_acc);
    end

    filtered_chain_check = struct();
    filtered_chain_check.snr_pts             = snr_pts;
    filtered_chain_check.N_trials_fc         = N_trials_fc;
    filtered_chain_check.mdl_acc             = fc_mdl_acc;
    filtered_chain_check.aic_acc             = fc_aic_acc;
    filtered_chain_check.rmse_pair_rootmusic = fc_rmse_rm;
    filtered_chain_check.rmse_pair_esprit    = fc_rmse_es;
    filtered_chain_check.p_res_rootmusic     = fc_pres_rm;
    filtered_chain_check.p_res_esprit        = fc_pres_es;
    filtered_chain_check.crlb_pair_rmse      = fc_crlb_pair;
    filtered_chain_check.eff_sinr_db         = fc_eff_sinr_db;
    filtered_chain_check.snr_loss_db         = snr_pts - fc_eff_sinr_db;

    % -------------------- 5. 按冻结 Schema 落盘 --------------------
    res = struct();
    res.N_trials             = N_trials;
    res.snr_list             = snr_list;
    res.N_list               = N_list;
    res.M_eff_N_list         = M_eff_N_list;
    res.snr_fixed_db         = snr_fixed_db;
    res.music_grid_floor_hz  = music_grid_floor_hz;
    res.subspace_fb_avg      = fb_sub;
    res.snr_sweep            = snr_sweep;
    res.n_sweep              = n_sweep;
    res.order_mismatch       = order_mismatch;
    res.filtered_chain_check = filtered_chain_check;

    save_path = fullfile(cfg.paths.results, 'exp4_mc_stats.mat');
    save(save_path, 'res');
    out = res;
end

% ==================== 局部辅助函数 ====================

function st = run_mc_point(N_trials, N, M, snr_db, freqs_true, amps_true, P_s, fs, nfft, ar_order, fb_sub, perm_mat, pair_idx, res_tol_hz)
    K = numel(freqs_true);
    L = N - M + 1;
    sigma2_v = P_s / 10^(snr_db / 10);
    n_vec = 0:(N - 1);
    omega_n = 2 * pi * (freqs_true(:) / fs) * n_vec; % K x N 预计算
    p_ar = min(ar_order, N - 2);
    f_hz_grid = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
    ar_opts = struct('ar_order', p_ar, 'welch_win', min(32, N), 'welch_overlap', min(16, floor(N/2)));

    K_aic_arr = zeros(N_trials, 1);
    K_mdl_arr = zeros(N_trials, 1);
    crlb_var_mat = zeros(N_trials, K);

    err_mus = zeros(N_trials, K);
    err_rm  = zeros(N_trials, K);
    err_es  = zeros(N_trials, K);
    err_ar  = zeros(N_trials, K);

    for t = 1:N_trials
        phases = 2 * pi * rand(1, K);
        s_bb = amps_true * exp(1j * (omega_n + phases(:)));
        v_main = sqrt(sigma2_v / 2) * (randn(1, N) + 1j * randn(1, N));
        x = s_bb + v_main;

        % 当次随机相位精确 CRLB 方差 (Hz^2)
        [~, cv_t] = calc_error_bound(freqs_true, amps_true, phases, sigma2_v, N, fs);
        crlb_var_mat(t, :) = cv_t;

        % 子空间法（MUSIC, Root-MUSIC, TLS-ESPRIT）+ AIC/MDL
        sub = freq_subspace(x, M, K, fs, nfft, fb_sub);
        en = est_source_num(sub.R_hat, L);
        K_aic_arr(t) = en.K_aic;
        K_mdl_arr(t) = en.K_mdl;

        err_mus(t, :) = match_err_circ(sub.f_music_hz, freqs_true, fs, perm_mat);
        err_rm(t, :)  = match_err_circ(sub.f_rootmusic_hz, freqs_true, fs, perm_mat);
        err_es(t, :)  = match_err_circ(sub.f_esprit_hz, freqs_true, fs, perm_mat);

        % AR(p) 参数谱法（直接调用 spec_classic_ar 确保与核心库完全同口径）
        cls = spec_classic_ar(x, fs, nfft, ar_opts);
        f_ar_est = extract_top_k_peaks_circ(cls.S_ar, f_hz_grid, K);
        err_ar(t, :) = match_err_circ(f_ar_est, freqs_true, fs, perm_mat);
    end

    st = struct();
    st.aic_acc   = 100 * mean(K_aic_arr == K);
    st.mdl_acc   = 100 * mean(K_mdl_arr == K);
    st.aic_over  = 100 * mean(K_aic_arr > K);
    st.mdl_over  = 100 * mean(K_mdl_arr > K);
    st.aic_under = 100 * mean(K_aic_arr < K);
    st.mdl_under = 100 * mean(K_mdl_arr < K);

    % 严格按总期望定律：先对 300 次随机相位方差求均值再开根号
    st.crlb_pair_rmse = sqrt(mean(crlb_var_mat(:, pair_idx), 'all'));
    st.crlb_all4_rmse = sqrt(mean(crlb_var_mat, 'all'));

    st.music     = summarize_method_err(err_mus, pair_idx, res_tol_hz);
    st.rootmusic = summarize_method_err(err_rm,  pair_idx, res_tol_hz);
    st.esprit    = summarize_method_err(err_es,  pair_idx, res_tol_hz);
    st.ar        = summarize_method_err(err_ar,  pair_idx, res_tol_hz);
end

function m_st = summarize_method_err(err_mat, pair_idx, res_tol_hz)
    err_pair = err_mat(:, pair_idx);
    is_res = all(err_pair < res_tol_hz, 2);
    p_res = 100 * mean(is_res);

    m_st = struct();
    m_st.p_res         = p_res;
    m_st.rmse_pair_all = sqrt(mean(err_pair.^2, 'all'));
    if p_res >= 20
        m_st.rmse_pair_res = sqrt(mean(err_pair(is_res, :).^2, 'all'));
    else
        m_st.rmse_pair_res = NaN;
    end
    m_st.rmse_all4 = sqrt(mean(err_mat.^2, 'all'));
end

function sw = init_sweep_struct(n_pts)
    z = zeros(1, n_pts);
    sw = struct();
    sw.aic_acc = z; sw.mdl_acc = z;
    sw.aic_over = z; sw.mdl_over = z;
    sw.aic_under = z; sw.mdl_under = z;
    sw.crlb_pair_rmse = z;
    sw.crlb_all4_rmse = z;
    m_empty = struct('rmse_pair_all', z, 'rmse_pair_res', nan(1, n_pts), 'rmse_all4', z, 'p_res', z);
    sw.music = m_empty;
    sw.rootmusic = m_empty;
    sw.esprit = m_empty;
    sw.ar = m_empty;
end

function sw = assign_sweep_point(sw, idx, st)
    sw.aic_acc(idx)        = st.aic_acc;
    sw.mdl_acc(idx)        = st.mdl_acc;
    sw.aic_over(idx)       = st.aic_over;
    sw.mdl_over(idx)       = st.mdl_over;
    sw.aic_under(idx)      = st.aic_under;
    sw.mdl_under(idx)      = st.mdl_under;
    sw.crlb_pair_rmse(idx) = st.crlb_pair_rmse;
    sw.crlb_all4_rmse(idx) = st.crlb_all4_rmse;

    methods = {'music', 'rootmusic', 'esprit', 'ar'};
    for k = 1:numel(methods)
        m = methods{k};
        sw.(m).rmse_pair_all(idx) = st.(m).rmse_pair_all;
        sw.(m).rmse_pair_res(idx) = st.(m).rmse_pair_res;
        sw.(m).rmse_all4(idx)     = st.(m).rmse_all4;
        sw.(m).p_res(idx)         = st.(m).p_res;
    end
end

function d_best = match_err_circ(f_est, f_true, fs, perm_mat)
    F_perm = f_est(perm_mat);
    D = abs(mod(F_perm - f_true + fs/2, fs) - fs/2);
    [~, idx_best] = min(sum(D.^2, 2));
    d_best = D(idx_best, :);
end

function f_peaks = extract_top_k_peaks_circ(S, f_hz, K)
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
