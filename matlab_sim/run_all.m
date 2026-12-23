function summary = run_all(opts)
% RUN_ALL 《现代信号处理》课程仿真全工程一键复现主入口（纯 MATLAB，零 Python 依赖）
%
% 用法:
%   run_all()                           % 默认：单元测试 + 全部5个实验 + 全部6张科研图表 + 产物自检
%   run_all(struct('run_tests', false)) % 跳过单元测试，仅运行实验与绘图
%   run_all(struct('skip_exp', true))   % 仅基于已有 results/*.mat 重新绘制全部6张图并自检
%
% 可选字段 (opts):
%   opts.run_tests  (logical, default true)  是否执行 verify/TestCourseAlgorithms.m 单元测试
%   opts.skip_exp   (logical, default false) 是否跳过 exp1~exp5 仿真（直接加载已有 .mat）
%   opts.skip_plot  (logical, default false) 是否跳过 plot_fig1~plot_fig6 绘图
%   opts.verbose    (logical, default true)  是否打印详细汇总表与产物清单
%
% 输出:
%   summary - 包含各阶段耗时、单元测试结果、核心实测指标与产物自检状态的结构体

    t_total = tic;

    % -------------------- 0. 解析选项与自动配置工程路径 --------------------
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    run_tests_flag = get_opt(opts, 'run_tests', true);
    skip_exp_flag  = get_opt(opts, 'skip_exp',  false);
    skip_plot_flag = get_opt(opts, 'skip_plot', false);
    verbose_flag   = get_opt(opts, 'verbose',   true);

    root_dir = fileparts(mfilename('fullpath'));
    addpath(root_dir, ...
        fullfile(root_dir, 'src'), ...
        fullfile(root_dir, 'experiments'), ...
        fullfile(root_dir, 'plotting'), ...
        fullfile(root_dir, 'verify'));

    cfg = config_params();

    if verbose_flag
        fprintf('========================================================================\n');
        fprintf('  《现代信号处理》低空微弱目标检测与特征提取 — 全流程一键复现 (run_all)\n');
        fprintf('  工程根目录: %s\n', root_dir);
        fprintf('  固定种子  : %d | 基带采样率: %d Hz | 短时观测: N=%d (瑞利限 %.3f Hz)\n', ...
            cfg.seed, cfg.fs, cfg.spec.N_short, cfg.fs / cfg.spec.N_short);
        fprintf('========================================================================\n\n');
    end

    summary = struct();
    summary.root_dir = root_dir;
    summary.timings_sec = struct();

    % -------------------- 1. 单元测试核验（可选，默认开启） --------------------
    if run_tests_flag
        fprintf('[STEP 1/4] 运行核心算法单元测试 (verify/TestCourseAlgorithms.m)...\n');
        t0 = tic;
        test_file = fullfile(root_dir, 'verify', 'TestCourseAlgorithms.m');
        if ~exist(test_file, 'file')
            error('run_all:MissingTestFile', '未找到单元测试文件: %s', test_file);
        end
        test_results = runtests(test_file);
        t_test = toc(t0);
        n_total = numel(test_results);
        n_pass  = sum([test_results.Passed]);
        n_fail  = sum([test_results.Failed]);
        n_inc   = sum([test_results.Incomplete]);
        summary.timings_sec.unit_tests = t_test;
        summary.unit_tests = struct('total', n_total, 'passed', n_pass, ...
            'failed', n_fail, 'incomplete', n_inc, 'all_passed', (n_fail == 0 && n_inc == 0));

        fprintf('           单元测试完成: %d/%d 通过 (失败 %d, 未完成 %d), 耗时 %.2f s\n\n', ...
            n_pass, n_total, n_fail, n_inc, t_test);
        if n_fail > 0 || n_inc > 0
            error('run_all:UnitTestFailed', '核心算法单元测试存在 %d 项失败，终止后续流程。', n_fail + n_inc);
        end
    else
        fprintf('[STEP 1/4] 已按配置跳过单元测试。\n\n');
        summary.unit_tests = struct('skipped', true);
    end

    % -------------------- 2. 依次执行五大核心仿真实验 --------------------
    exp_list = {
        'exp1', 'exp1_echo_ddc',            'exp1_echo_ddc.mat',            '实验1：回波建模与数字正交解调';
        'exp2', 'exp2_clutter_suppression', 'exp2_clutter_suppression.mat', '实验2：强杂波自适应抑制与小样本MWF';
        'exp3', 'exp3_highres_spec',        'exp3_highres_spec.mat',        '实验3：短时观测高分辨谱与APES幅度估计';
        'exp4', 'exp4_mc_stats',            'exp4_mc_stats.mat',            '实验4：300次MC统计、AIC/MDL与CRLB界';
        'exp5', 'exp5_uav_vs_bird',         'exp5_uav_vs_bird.mat',         '实验5：全链路UAV/飞鸟盲辨识与综合对比'
    };

    exp_res = struct();
    if ~skip_exp_flag
        fprintf('[STEP 2/4] 依次运行 5 个仿真实验 (exp1 ~ exp5)...\n');
        for i = 1:size(exp_list, 1)
            key   = exp_list{i, 1};
            fn    = exp_list{i, 2};
            label = exp_list{i, 4};
            fprintf('  -> [%d/5] %s (%s)...\n', i, label, fn);
            t0 = tic;
            exp_res.(key) = invoke_with_cfg(fn, cfg);
            dt = toc(t0);
            summary.timings_sec.(key) = dt;
            fprintf('     完成 (%s), 耗时 %.2f s\n', fn, dt);
        end
        fprintf('\n');
    else
        fprintf('[STEP 2/4] 跳过仿真运行，直接加载已有 results/*.mat ...\n');
        for i = 1:size(exp_list, 1)
            key = exp_list{i, 1};
            mat_path = fullfile(cfg.paths.results, exp_list{i, 3});
            if ~exist(mat_path, 'file')
                error('run_all:MissingMat', 'skip_exp=true 但缺失结果文件: %s', mat_path);
            end
            tmp = load(mat_path, 'res');
            exp_res.(key) = tmp.res;
        end
        fprintf('           全部 5 个 .mat 数据已加载。\n\n');
    end

    % -------------------- 3. 依次生成全部 6 张科研发表级图表 --------------------
    plot_list = {
        'fig1', 'plot_fig1_ddc',             '图1：回波建模、DDC解调与频偏影响';
        'fig2', 'plot_fig2_lms_spectrum',    '图2：自适应滤波学习曲线与杂波抑制频谱';
        'fig3', 'plot_fig3_mwf_smallsample', '图3：小样本MWF降阶优势与目标保幅对比';
        'fig4', 'plot_fig4_highres',         '图4：短观测超瑞利分辨与APES无偏幅度还原';
        'fig5', 'plot_fig5_aic_mdl',         '图5：AIC/MDL源数估计统计与错估畸变';
        'fig6', 'plot_fig6_rmse_crlb',       '图6：300次MC频率估计RMSE、分辨概率与CRLB'
    };

    if ~skip_plot_flag
        fprintf('[STEP 3/4] 依次生成 6 张科研图表 (600 DPI PNG + 矢量 PDF)...\n');
        for i = 1:size(plot_list, 1)
            key   = plot_list{i, 1};
            fn    = plot_list{i, 2};
            label = plot_list{i, 3};
            fprintf('  -> [%d/6] %s (%s)...\n', i, label, fn);
            t0 = tic;
            invoke_with_cfg(fn, cfg);
            dt = toc(t0);
            summary.timings_sec.(key) = dt;
            fprintf('     完成 (%s), 耗时 %.2f s\n', fn, dt);
        end
        fprintf('\n');
    else
        fprintf('[STEP 3/4] 已按配置跳过图表绘制。\n\n');
    end

    % -------------------- 4. 关键指标汇总表与产物自检清单 --------------------
    fprintf('[STEP 4/4] 汇总关键实测指标并执行全产物自检...\n\n');

    if verbose_flag
        print_key_metrics_summary(cfg, exp_res);
    end

    manifest = build_expected_manifest(cfg);
    [all_ok, check_table] = verify_manifest(manifest, verbose_flag);

    summary.total_time_sec = toc(t_total);
    summary.all_artifacts_ok = all_ok;
    summary.manifest = check_table;
    summary.exp_res = exp_res;

    fprintf('\n========================================================================\n');
    if all_ok
        fprintf('  [PASS] 全工程一键复现圆满完成！全部 %d 项产物校验通过，总耗时 %.2f s。\n', ...
            size(check_table, 1), summary.total_time_sec);
    else
        n_miss = sum(~[check_table.exists] | ~[check_table.non_empty]);
        fprintf('  [WARN] 流程执行完毕但有 %d/%d 项产物缺失或为空，请核查上方清单！总耗时 %.2f s。\n', ...
            n_miss, size(check_table, 1), summary.total_time_sec);
    end
    fprintf('========================================================================\n');
end

% ==================== 局部辅助函数 ====================

function val = get_opt(s, name, default_val)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        val = s.(name);
    else
        val = default_val;
    end
end

function out = invoke_with_cfg(fn_name, cfg)
    fh = str2func(fn_name);
    try
        nin = nargin(fh);
    catch
        nin = 1;
    end
    try
        nout = nargout(fh);
    catch
        nout = 0;
    end

    if nin == 0
        if nout ~= 0
            out = fh();
        else
            fh();
            out = [];
        end
    else
        if nout ~= 0
            out = fh(cfg);
        else
            fh(cfg);
            out = [];
        end
    end
end

function print_key_metrics_summary(cfg, er)
    fprintf('---------------------- 关键实测指标汇总表 (Single Source of Truth) ----------------------\n');

    % --- Exp 1 ---
    if isfield(er, 'exp1') && isfield(er.exp1, 'metrics')
        m1 = er.exp1.metrics;
        fprintf('[Exp1 回波与DDC] DDC相对误差 = %.4f%% (<0.5%%) | 实测频偏 = %.3f Hz (理论 -%.1f Hz)\n', ...
            100 * m1.ddc_rel_err, m1.meas_freq_shift_hz, cfg.cfo_demo_hz);
        fprintf('                 解调基带实测 SNR = %.2f dB, CSR = %.2f dB | 相位斜率误差 = %.2e rad/samp\n', ...
            m1.snr_bb_meas_db, m1.csr_bb_meas_db, m1.phase_slope_err);
    end

    % --- Exp 2 ---
    if isfield(er, 'exp2')
        r2 = er.exp2;
        if isfield(r2, 'eigen_check')
            ec = r2.eigen_check;
            fprintf('[Exp2 杂波抑制 ] lambda_max = %.1f, 2/lambda_max = %.2e | 稳态输出 SINR(dB): ', ...
                ec.lambda_max, ec.mu_upper_bound);
        else
            fprintf('[Exp2 杂波抑制 ] 稳态输出 SINR(dB): ');
        end
        if isfield(r2, 'learn') && isfield(r2.learn, 'ss_sinr_db')
            ss = r2.learn.ss_sinr_db;
            fprintf('MWF=%.2f, Wiener=%.2f, VSS=%.2f, NLMS=%.2f, LMS=%.2f\n', ...
                get_f(ss, 'mwf'), get_f(ss, 'wiener'), get_f(ss, 'vss_lms'), ...
                get_f(ss, 'nlms'), get_f(ss, 'lms'));
        else
            fprintf('\n');
        end
        if isfield(r2, 'small_sample')
            sm = r2.small_sample;
            [best20, d20] = max(sm.sinr_mwf_db(1, :));
            [best28, d28] = max(sm.sinr_mwf_db(2, :));
            fprintf('                 小样本秩亏(M=%d): N=20 MWF(D=%d)=%.2f vs Wiener=%.2f dB (%+.2f dB) | ', ...
                sm.M_high, sm.D_list(d20), best20, sm.sinr_wiener_db(1), best20 - sm.sinr_wiener_db(1));
            fprintf('N=28 MWF(D=%d)=%.2f vs Wiener=%.2f dB (%+.2f dB)\n', ...
                sm.D_list(d28), best28, sm.sinr_wiener_db(2), best28 - sm.sinr_wiener_db(2));
        end
        if isfield(r2, 'amp_preserve')
            ap = r2.amp_preserve;
            fprintf('                 4频保幅比: MWF=[%.3f,%.3f,%.3f,%.3f] vs LP=[%.3f,%.3f,%.3f,%.3f] (40Hz畸变%.1fdB)\n', ...
                ap.gain_mwf, ap.gain_lp_analytic, ap.distort_lp_db(1));
        end
    end

    % --- Exp 3 ---
    if isfield(er, 'exp3')
        r3 = er.exp3;
        sf = r3.spec_filt;
        am = r3.amp_mc100;
        fprintf('[Exp3 短时高分辨] N=%d (瑞利限 %.3f Hz) 滤后SINR=%.2f dB | 180/191 Hz估计: Root-MUSIC=[%.2f, %.2f], ESPRIT=[%.2f, %.2f] Hz\n', ...
            r3.N_short, r3.rayleigh_hz, r3.sinr_short_filt_db, ...
            sf.f_rootmusic_hz(2), sf.f_rootmusic_hz(3), sf.f_esprit_hz(2), sf.f_esprit_hz(3));
        fprintf('                 100次MC幅度相对误差(%%): APES=[%+.1f, %+.1f, %+.1f, %+.1f] vs MVDR=[%+.1f, %+.1f, %+.1f, %+.1f]\n', ...
            am.apes_rel_err_pct, am.mvdr_rel_err_pct);
    end

    % --- Exp 4 ---
    if isfield(er, 'exp4')
        r4 = er.exp4;
        sw = r4.snr_sweep;
        [~, idx16] = min(abs(r4.snr_list - 16));
        [~, idx22] = min(abs(r4.snr_list - 22));
        fprintf('[Exp4 300次MC  ] SNR=%2ddB: MDL=%.1f%% vs AIC=%.1f%% | RMSE(Hz): RM=%.2f, ESP=%.2f, MUS=%.2f, CRLB=%.2f (P_res RM=%.1f%%)\n', ...
            r4.snr_list(idx16), sw.mdl_acc(idx16), sw.aic_acc(idx16), ...
            sw.rootmusic.rmse_pair_all(idx16), sw.esprit.rmse_pair_all(idx16), ...
            sw.music.rmse_pair_all(idx16), sw.crlb_pair_rmse(idx16), sw.rootmusic.p_res(idx16));
        fprintf('                 SNR=%2ddB: MDL=%.1f%% vs AIC=%.1f%% | RMSE(Hz): RM=%.2f, ESP=%.2f, MUS=%.2f, CRLB=%.2f (P_res RM=%.1f%%)\n', ...
            r4.snr_list(idx22), sw.mdl_acc(idx22), sw.aic_acc(idx22), ...
            sw.rootmusic.rmse_pair_all(idx22), sw.esprit.rmse_pair_all(idx22), ...
            sw.music.rmse_pair_all(idx22), sw.crlb_pair_rmse(idx22), sw.rootmusic.p_res(idx22));
        ns = r4.n_sweep;
        fprintf('                 N扫描(SNR=%ddB): N=%d RMSE(RM)=%.2f Hz(P_res=%.0f%%) -> N=%d RMSE(RM)=%.2f Hz vs CRLB=%.2f Hz\n', ...
            r4.snr_fixed_db, r4.N_list(1), ns.rootmusic.rmse_pair_all(1), ns.rootmusic.p_res(1), ...
            r4.N_list(end), ns.rootmusic.rmse_pair_all(end), ns.crlb_pair_rmse(end));
    end

    % --- Exp 5 ---
    if isfield(er, 'exp5')
        r5 = er.exp5;
        fprintf('[Exp5 盲辨识   ] SNR=%ddB(100次MC): UAV=%.1f%% (ΔF=%.1fHz, SBPR=%+.2fdB), Bird=%.1f%% (ΔF=%.1fHz, SBPR=%+.2fdB) -> 综合=%.1f%%\n', ...
            r5.snr_main_db, r5.uav_snr15.cls_acc_pct, r5.uav_snr15.span_mean_hz, r5.uav_snr15.sbpr_mean_db, ...
            r5.bird_snr15.cls_acc_pct, r5.bird_snr15.span_mean_hz, r5.bird_snr15.sbpr_mean_db, r5.overall_acc_15);
        fprintf('                 SNR=%ddB鲁棒工况: UAV=%.1f%%, Bird=%.1f%% -> 综合=%.1f%%\n', ...
            r5.snr_robust_db, r5.uav_snr6.cls_acc_pct, r5.bird_snr6.cls_acc_pct, r5.overall_acc_6);
    end
    fprintf('-----------------------------------------------------------------------------------------\n\n');
end

function v = get_f(s, name)
    if isstruct(s) && isfield(s, name)
        v = s.(name);
    else
        v = NaN;
    end
end

function manifest = build_expected_manifest(cfg)
    rdir = cfg.paths.results;
    fdir = cfg.paths.figures;

    % 自动兼容 table2 文件名（优先以 exp5 实际落盘文件为准）
    t2_name = 'table2_algorithm_comparison.csv';
    if ~exist(fullfile(rdir, t2_name), 'file') && exist(fullfile(rdir, 'table2_algo_comparison.csv'), 'file')
        t2_name = 'table2_algo_comparison.csv';
    end

    manifest = {
        'MAT', fullfile(rdir, 'exp1_echo_ddc.mat'),            1024;
        'MAT', fullfile(rdir, 'exp2_clutter_suppression.mat'), 1024;
        'MAT', fullfile(rdir, 'exp3_highres_spec.mat'),        1024;
        'MAT', fullfile(rdir, 'exp4_mc_stats.mat'),            1024;
        'MAT', fullfile(rdir, 'exp5_uav_vs_bird.mat'),         1024;
        'CSV', fullfile(rdir, 'table1_uav_vs_bird.csv'),       200;
        'CSV', fullfile(rdir, t2_name),                        500;
        'PNG', fullfile(fdir, 'fig1_echo_ddc.png'),            10000;
        'PDF', fullfile(fdir, 'fig1_echo_ddc.pdf'),            5000;
        'PNG', fullfile(fdir, 'fig2_lms_clutter.png'),         10000;
        'PDF', fullfile(fdir, 'fig2_lms_clutter.pdf'),         5000;
        'PNG', fullfile(fdir, 'fig3_mwf_smallsample.png'),     10000;
        'PDF', fullfile(fdir, 'fig3_mwf_smallsample.pdf'),     5000;
        'PNG', fullfile(fdir, 'fig4_highres_spec.png'),        10000;
        'PDF', fullfile(fdir, 'fig4_highres_spec.pdf'),        5000;
        'PNG', fullfile(fdir, 'fig5_aic_mdl_mismatch.png'),    10000;
        'PDF', fullfile(fdir, 'fig5_aic_mdl_mismatch.pdf'),    5000;
        'PNG', fullfile(fdir, 'fig6_mc_rmse_crlb.png'),        10000;
        'PDF', fullfile(fdir, 'fig6_mc_rmse_crlb.pdf'),        5000;
    };
end

function [all_ok, tbl] = verify_manifest(manifest, verbose_flag)
    n = size(manifest, 1);
    tbl = repmat(struct('type', '', 'path', '', 'exists', false, 'bytes', 0, 'non_empty', false), n, 1);
    all_ok = true;

    if verbose_flag
        fprintf('------------------------------ 产物自检清单 (%d 项) ------------------------------\n', n);
        fprintf('  %-4s | %-6s | %10s | %s\n', '类型', '状态', '大小 (KB)', '文件路径');
        fprintf('  -----+--------+------------+----------------------------------------------------\n');
    end

    for i = 1:n
        ftype    = manifest{i, 1};
        fpath    = manifest{i, 2};
        min_byte = manifest{i, 3};
        ex = exist(fpath, 'file') == 2;
        if ex
            info = dir(fpath);
            sz = info.bytes;
        else
            sz = 0;
        end
        ok = ex && (sz >= min_byte);
        if ~ok
            all_ok = false;
        end
        tbl(i).type      = ftype;
        tbl(i).path      = fpath;
        tbl(i).exists    = ex;
        tbl(i).bytes     = sz;
        tbl(i).non_empty = ok;

        if verbose_flag
            if ok
                st_str = 'OK';
            elseif ex
                st_str = 'SMALL';
            else
                st_str = 'MISS';
            end
            [~, fname, fext] = fileparts(fpath);
            fprintf('  %-4s | [%-4s] | %10.1f | %s%s\n', ftype, st_str, sz / 1024, fname, fext);
        end
    end

    if verbose_flag
        fprintf('---------------------------------------------------------------------------------\n');
    end
end
