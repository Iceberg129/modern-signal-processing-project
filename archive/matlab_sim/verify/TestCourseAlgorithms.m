classdef TestCourseAlgorithms < matlab.unittest.TestCase
% TESTCOURSEALGORITHMS 核验全部自编课本算法：复现讲义例题并与MATLAB内置函数互验

    methods (TestClassSetup)
        function addProjectPaths(testCase)
            root_dir = fileparts(fileparts(mfilename('fullpath')));
            addpath(root_dir);
            addpath(fullfile(root_dir, 'src'));
            testCase.addTeardown(@() rmpath(fullfile(root_dir, 'src')));
        end
    end

    methods (Test)
        function testDigitalDDCAccuracyAndCFO(testCase)
            % 核验第1章数字正交解调：无噪单音解调精度、频偏响应与偶数阶保护
            fs = 1000; decim = 4; fs_if = fs * decim; fc = 1000;
            N_bb = 256; N_if = N_bb * decim;
            n_if = 0:(N_if - 1);
            f0 = 120; A0 = 1.5; phi0 = 0.7;
            s_bb_if = A0 * exp(1j * (2 * pi * (f0 / fs_if) * n_if + phi0));
            x_if = real(s_bb_if .* exp(1j * 2 * pi * (fc / fs_if) * n_if));

            [u_bb, ~, ~, ~] = digital_ddc(x_if, fs_if, fc, decim, 64, 0.20, 0, 0);
            % 避开首尾滤波器瞬态，核对稳态区幅度与频率
            idx = 30:(N_bb - 30);
            s_ref = A0 * exp(1j * (2 * pi * (f0 / fs) * (0:N_bb-1) + phi0));
            rel_err = norm(u_bb(idx) - s_ref(idx)) / norm(s_ref(idx));
            testCase.verifyLessThan(rel_err, 5e-3, '理想数字正交解调复包络相对误差应小于0.5%');

            % 注入载波频偏 +10 Hz，解调后信号频率应偏移 -10 Hz (即 110 Hz)
            cfo = 10;
            [u_cfo, ~, ~, ~] = digital_ddc(x_if, fs_if, fc, decim, 64, 0.20, cfo, 0);
            nfft = 4096;
            f_axis = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
            [~, pk] = max(abs(fftshift(fft(u_cfo(idx), nfft))));
            testCase.verifyEqual(f_axis(pk), f0 - cfo, 'AbsTol', 1.0, '载波频偏引起的基带频移应与第1章公式一致');

            % 奇数阶 FIR 应触发偶数阶断言
            testCase.verifyError(@() digital_ddc(x_if, fs_if, fc, decim, 63, 0.20, 0, 0), ...
                'digital_ddc:InvalidFirOrder', '奇数阶 fir_order 应被断言拦截');
        end

        function testMWFMatchesTextbookAndFullWiener(testCase)
            % 1. 独立复现第4章 例4.2.6 & 例4.5.7（PPT P27, P40, P99-P102）
            % 严格采用讲义原题给定数值，打破循环论证
            R0 = [1.0997, 0.4997; 0.4997, 1.0997];
            p0 = [0.5270; -0.4458];
            sigma2_d = 0.9486;
            w_opt = R0 \ p0;

            testCase.verifyEqual(w_opt, [0.8361; -0.7853], 'AbsTol', 2e-4, ...
                '维纳-霍夫最优权向量应匹配第4章例4.2.6真值 [0.8361; -0.7853]^T');

            res_stats = filter_mwf('stats', R0, p0, sigma2_d, 2);
            testCase.verifyEqual(res_stats.delta(1), 0.6903, 'AbsTol', 2e-4, ...
                '算法4.2首级互相关范数 delta(1) 应匹配第4章例4.5.7真值 0.6903');
            testCase.verifyEqual(res_stats.w_stage(1), 1.1455, 'AbsTol', 2e-4, ...
                '算法4.2首级标量权值 w_stage(1) 应匹配第4章例4.5.7真值 1.1455');
            testCase.verifyEqual(res_stats.J_min, 0.1579, 'AbsTol', 2e-4, ...
                '算法4.2应独立复现第4章例4.2.6/4.5.7最小均方误差 0.1579');
            testCase.verifyEqual(res_stats.w_equiv, w_opt, 'AbsTol', 1e-10, ...
                '满级多级维纳等价权向量应与维纳-霍夫最优解完全一致');

            % 2. 验证算法4.3（基于观测数据，免求逆）在满级 D=M 时精确等价于样本维纳滤波
            rng(42);
            M = 8; N = 400;
            u = filter(1, [1, -0.7, 0.2], (randn(1, N) + 1j * randn(1, N)) / sqrt(2));
            h_true = [1.0; 0.5*exp(1j*0.3); -0.3; 0.2*exp(-1j*0.5)];
            d = filter(h_true, 1, u) + 0.1 * (randn(1, N) + 1j * randn(1, N));

            res_w = filter_wiener_lms(u, d, M, 'wiener', struct('reg', 0));
            res_mwf = filter_mwf('data', u, d, M, M);

            testCase.verifyEqual(res_mwf.e0(M:end), res_w.e(M:end), 'AbsTol', 1e-9, ...
                '算法4.3在满级分解 D=M 时输出误差必须精确等于样本维纳滤波');
            testCase.verifyEqual(res_mwf.w_equiv, res_w.w, 'AbsTol', 1e-8, ...
                '算法4.3满级等价权向量应与直接求解维纳-霍夫方程一致');
        end

        function testMWFEdgeCasesRankDeficientAndZeroCorr(testCase)
            % 1. 小样本 D > L 秩亏安全回归测试（N=20, M=16 => L=5, 请求 D=16）
            cfg = config_params();
            rng(cfg.seed);
            sig = gen_echo_signal(cfg, 20, 'uav', 25, 15);
            M = 16; L = 20 - M + 1;
            res_rd = filter_mwf('data', sig.c_ref, sig.d_main, M, M);
            testCase.verifyLessThanOrEqual(res_rd.D_eff, L, ...
                '小样本 D > L 时 MWF 有效分解级数应受限幅保护不超过 L');
            testCase.verifyTrue(all(isfinite(res_rd.w_equiv)) && all(isfinite(res_rd.e0)), ...
                '小样本 D > L 时 MWF 输出不得出现 NaN/Inf');
            testCase.verifyLessThan(norm(res_rd.w_equiv), 20, ...
                '小样本 D > L 时 MWF 等价权范数不得发生秩亏数值爆炸');

            % 2. 零互相关（m==1 提前退出）在 data 与 stats 模式均应优雅返回 D_eff=0
            N_z = 64; M_z = 8;
            rng(99);
            d_z = (randn(1, N_z) + 1j * randn(1, N_z)) / sqrt(2);
            u_z = zeros(1, N_z);
            res_data0 = filter_mwf('data', u_z, d_z, M_z, 4);
            testCase.verifyEqual(res_data0.D_eff, 0, '零输入 data 模式应返回 D_eff=0');
            testCase.verifyEqual(res_data0.w_equiv, zeros(M_z, 1), '零输入 data 模式应返回零权向量');
            testCase.verifyEqual(res_data0.d_hat0, zeros(1, N_z), '零输入 data 模式估计输出应全零');
            testCase.verifyEqual(res_data0.e0, d_z, '零输入 data 模式误差应等于原始期望信号');

            res_stats0 = filter_mwf('stats', eye(M_z), zeros(M_z, 1), 1.75, 4);
            testCase.verifyEqual(res_stats0.D_eff, 0, '零互相关 stats 模式应返回 D_eff=0');
            testCase.verifyEqual(res_stats0.w_equiv, zeros(M_z, 1), '零互相关 stats 模式应返回零权向量');
            testCase.verifyEqual(res_stats0.J_min, 1.75, 'AbsTol', 1e-12, ...
                '零互相关 stats 模式 J_min 应等于 sigma2_d0');
        end

        function testAdaptiveLMSConvergence(testCase)
            % 直接读取 config_params.m 中 cfg.filt 校准参数，多随机种子验证全族算法稳定收敛
            cfg = config_params();
            M = cfg.filt.M_adapt;
            N = cfg.filt.N_long;
            seeds = cfg.seed + (0:9);

            for s_idx = 1:numel(seeds)
                rng(seeds(s_idx));
                sig = gen_echo_signal(cfg, N, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
                P_in = mean(abs(sig.d_main).^2);

                res_lms = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'lms', ...
                    struct('mu', cfg.filt.lms_mu));
                res_nlms = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'nlms', ...
                    struct('mu', cfg.filt.nlms_mu, 'eps', cfg.filt.nlms_eps));
                res_vss = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'vss_lms', ...
                    struct('alpha', cfg.filt.vss_alpha, 'gamma', cfg.filt.vss_gamma, ...
                           'mu_max', cfg.filt.vss_mu_max, 'mu_min', cfg.filt.vss_mu_min));
                res_leaky = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'leaky_lms', ...
                    struct('mu', cfg.filt.lms_mu, 'alpha', cfg.filt.leaky_alpha));
                res_sd = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'sd', ...
                    struct('mu', cfg.filt.sd_mu));

                methods_res = {res_lms, res_nlms, res_vss, res_leaky, res_sd};
                methods_name = {'LMS', 'NLMS', 'VSS-LMS', 'Leaky-LMS', 'SD'};
                for m_idx = 1:numel(methods_res)
                    r = methods_res{m_idx};
                    testCase.verifyTrue(all(isfinite(r.e)) && all(isfinite(r.w)), ...
                        sprintf('%s 在种子 %d 下必须保持数值稳定不发散', methods_name{m_idx}, seeds(s_idx)));
                    supp_db = 10 * log10(mean(r.mse(end-200:end)) / P_in);
                    testCase.verifyLessThan(supp_db, -15, ...
                        sprintf('%s 在种子 %d 下稳态干扰抑制应优于 15 dB (实际 %.2f dB)', ...
                        methods_name{m_idx}, seeds(s_idx), supp_db));
                    % 统一核验 w_hist 末列与最终权向量一致（含 SD 与 LMS 族）
                    testCase.verifyEqual(r.w_hist(:, end), r.w, 'AbsTol', 1e-12, ...
                        sprintf('%s 的 w_hist(:,end) 应与最终更新权向量 w 一致', methods_name{m_idx}));
                end
            end

            % 验证单通道 LP(p=3) 白化正常运行且总功率显著下降
            rng(cfg.seed);
            sig = gen_echo_signal(cfg, N, 'uav', cfg.clutter.csr_db, cfg.clutter.snr_db_default);
            res_lp = filter_wiener_lms(sig.d_main, sig.d_main, cfg.filt.lp_order, 'lp_whiten');
            testCase.verifyTrue(all(isfinite(res_lp.e)), 'LP 白化输出应全部有限');
            testCase.verifyLessThan(10 * log10(mean(res_lp.mse(50:end)) / mean(abs(sig.d_main).^2)), -15, ...
                '单通道 LP 白化应对强 AR(3) 杂波总功率提供显著抑制');
        end

        function testLevinsonDurbinMatchesBuiltIn(testCase)
            % 核对自编 Levinson-Durbin (算法3.2) 与 MATLAB 内置 levinson 的数值一致性
            rng(123);
            N = 256; p = 10;
            x = filter(1, [1, -1.2, 0.55], (randn(1, N) + 1j * randn(1, N)) / sqrt(2));
            out = spec_classic_ar(x, 1000, 1024, struct('ar_order', p));

            [a_ref, e_ref] = levinson(out.r_biased, p);
            testCase.verifyEqual(out.ar_a, a_ref, 'AbsTol', 1e-11, ...
                '自编Levinson-Durbin算法系数应与MATLAB内置levinson完全一致');
            testCase.verifyEqual(out.ar_sigma2, real(e_ref), 'AbsTol', 1e-11, ...
                '自编Levinson-Durbin噪声方差估计应与MATLAB内置一致');
        end

        function testSubspaceAndAPESTextbookExample(testCase)
            % 对齐第3章 例3.4 / 例3.5 / 例3.6 / 例3.7 / 例3.8 真实参数与矩阵维数 M
            % 例3.4 (P99): f=[0.10, 0.25, 0.27], sigma^2=0.001, SNR=[30, 30, 27] dB => A=[1, 1, sqrt(0.5)]
            % 例3.5 (P114): APES 另展示 A=[1, 1, 0.5], M=4,8；例3.6 MUSIC M=8；例3.7 Root-MUSIC M=16；例3.8 ESPRIT M=8
            rng(2026);
            N = 64; fs = 1.0; n = 0:(N - 1);
            f_true = [0.10, 0.25, 0.27];
            amps_34 = [1.0, 1.0, sqrt(0.5)]; % 对应 SNR = [30, 30, 27] dB (sigma^2 = 0.001)
            phi = 2 * pi * rand(1, 3);
            sigma2 = 0.001;
            noise = sqrt(sigma2 / 2) * (randn(1, N) + 1j * randn(1, N));

            s34 = zeros(1, N);
            for k = 1:3
                s34 = s34 + amps_34(k) * exp(1j * (2 * pi * f_true(k) * n + phi(k)));
            end
            x34 = s34 + noise;

            % 1. 例3.4 MVDR (M=16) 应清晰分辨三频
            ma16 = spec_mvdr_apes(x34, 16, fs, 4096, false);
            P_prev = [ma16.P_mvdr(end), ma16.P_mvdr(1:end-1)];
            P_next = [ma16.P_mvdr(2:end), ma16.P_mvdr(1)];
            pk_idx = find((ma16.P_mvdr > P_prev) & (ma16.P_mvdr >= P_next));
            [~, ord] = sort(ma16.P_mvdr(pk_idx), 'descend');
            f_mvdr = sort(ma16.f_hz(pk_idx(ord(1:3))));
            testCase.verifyEqual(f_mvdr, f_true, 'AbsTol', 5e-3, ...
                'MVDR (M=16) 应准确分辨第3章例3.4三个频率');

            % 2. 例3.5 APES 幅度无偏性核对（P114 A=[1, 1, 0.5], M=8 及 M=16）
            amps_35 = [1.0, 1.0, 0.5];
            s35 = zeros(1, N);
            for k = 1:3
                s35 = s35 + amps_35(k) * exp(1j * (2 * pi * f_true(k) * n + phi(k)));
            end
            x35 = s35 + noise;
            ma8_apes = spec_mvdr_apes(x35, 8, fs, 4096, false);
            ma16_apes = spec_mvdr_apes(x35, 16, fs, 4096, false);
            for k = 1:3
                [~, idx_f] = min(abs(ma8_apes.f_hz - f_true(k)));
                amp_err8 = abs(ma8_apes.amp_apes(idx_f) - amps_35(k)) / amps_35(k);
                amp_err16 = abs(ma16_apes.amp_apes(idx_f) - amps_35(k)) / amps_35(k);
                testCase.verifyLessThan(amp_err8, 0.08, ...
                    sprintf('例3.5 APES (M=8) 对频率 %.2f 幅度相对误差应小于 8%%', f_true(k)));
                testCase.verifyLessThan(amp_err16, 0.08, ...
                    sprintf('APES (M=16) 对频率 %.2f 幅度相对误差应小于 8%%', f_true(k)));
            end

            % 3. 例3.6 MUSIC (M=8) 与 例3.8 ESPRIT (M=8)
            sub8 = freq_subspace(x34, 8, 3, fs, 4096, false);
            testCase.verifyEqual(sub8.f_music_hz, f_true, 'AbsTol', 5e-3, ...
                'MUSIC (M=8) 应准确复现第3章例3.6三频分辨精度');
            testCase.verifyEqual(sub8.f_esprit_hz, f_true, 'AbsTol', 3e-3, ...
                'ESPRIT (M=8) 应准确复现第3章例3.8三频分辨精度');

            % 4. 例3.7 Root-MUSIC (M=16)
            sub16 = freq_subspace(x34, 16, 3, fs, 4096, false);
            testCase.verifyEqual(sub16.f_rootmusic_hz, f_true, 'AbsTol', 3e-3, ...
                'Root-MUSIC (M=16) 应准确复现第3章例3.7三频分辨精度');

            % 5. AIC & MDL 信号源个数核对（N_eff = L = N - M + 1）
            sn = est_source_num(sub16.R_hat, N - 16 + 1);
            testCase.verifyEqual(sn.K_mdl, 3, '高信噪比下 MDL 应准确估计出3个信号源');
            testCase.verifyEqual(sn.K_aic, 3, '高信噪比下 AIC 应准确估计出3个信号源');
        end

        function testHighSNRRootMusicAndUAVSubspace(testCase)
            cfg = config_params();
            fs = cfg.fs;
            N = cfg.spec.N_short;
            f_uav = sort(cfg.uav.freqs_hz);
            amps_uav = cfg.uav.amps;
            K = cfg.uav.K;
            n = 0:(N - 1);

            % 1. 极高 SNR (80 dB) 与无噪场景：验证 Root-MUSIC 不重复选中倒易双生根而丢频
            rng(202601);
            phi = 2 * pi * rand(1, K);
            s_clean = zeros(1, N);
            for k = 1:K
                s_clean = s_clean + amps_uav(k) * exp(1j * (2 * pi * (cfg.uav.freqs_hz(k) / fs) * n + phi(k)));
            end
            P_s = sum(amps_uav.^2);
            x_80db = s_clean + sqrt((P_s / 10^8) / 2) * (randn(1, N) + 1j * randn(1, N));

            for fb = [false, true]
                sub_clean = freq_subspace(s_clean, 16, K, fs, 4096, fb);
                sub_80 = freq_subspace(x_80db, 16, K, fs, 4096, fb);
                testCase.verifyEqual(sub_clean.f_rootmusic_hz, f_uav, 'AbsTol', 1e-2, ...
                    sprintf('无噪场景 (fb=%d) Root-MUSIC 必须准确恢复全部4频不得重复选根', fb));
                testCase.verifyEqual(sub_80.f_rootmusic_hz, f_uav, 'AbsTol', 5e-2, ...
                    sprintf('80 dB 高 SNR (fb=%d) Root-MUSIC 必须准确恢复全部4频不得重复选根', fb));
                testCase.verifyEqual(sub_clean.f_esprit_hz, f_uav, 'AbsTol', 1e-2, ...
                    sprintf('无噪场景 (fb=%d) ESPRIT 必须精确恢复全部4频', fb));
            end

            % 2. UAV 4频 (含180/191 Hz超瑞利双频) 15 dB / 20 dB 回归：验证 ESPRIT 与 Root-MUSIC 精度及 fb_avg 一致性
            n_trials = 20;
            err_rm_16_15 = zeros(n_trials, K);
            err_es_16_15 = zeros(n_trials, K);
            err_rm_20fb_15 = zeros(n_trials, K);
            err_es_20fb_15 = zeros(n_trials, K);
            err_rm_16_20 = zeros(n_trials, K);
            err_es_16_20 = zeros(n_trials, K);
            fb_diff_max = 0;

            rng(202602);
            for tr = 1:n_trials
                phi_t = 2 * pi * rand(1, K);
                s_t = zeros(1, N);
                for k = 1:K
                    s_t = s_t + amps_uav(k) * exp(1j * (2 * pi * (cfg.uav.freqs_hz(k) / fs) * n + phi_t(k)));
                end
                w_unit = (randn(1, N) + 1j * randn(1, N)) / sqrt(2);
                x_15 = s_t + sqrt(P_s / 10^(15 / 10)) * w_unit;
                x_20 = s_t + sqrt(P_s / 10^(20 / 10)) * w_unit;

                sub16_f  = freq_subspace(x_15, 16, K, fs, 4096, false);
                sub16_fb = freq_subspace(x_15, 16, K, fs, 4096, true);
                sub20_fb = freq_subspace(x_15, 20, K, fs, 4096, true);
                sub16_20 = freq_subspace(x_20, 16, K, fs, 4096, false);

                err_rm_16_15(tr, :)   = sub16_f.f_rootmusic_hz - f_uav;
                err_es_16_15(tr, :)   = sub16_f.f_esprit_hz - f_uav;
                err_rm_20fb_15(tr, :) = sub20_fb.f_rootmusic_hz - f_uav;
                err_es_20fb_15(tr, :) = sub20_fb.f_esprit_hz - f_uav;
                err_rm_16_20(tr, :)   = sub16_20.f_rootmusic_hz - f_uav;
                err_es_16_20(tr, :)   = sub16_20.f_esprit_hz - f_uav;
                fb_diff_max = max(fb_diff_max, norm(sub16_fb.f_esprit_hz - sub16_f.f_esprit_hz));
            end

            % M=16, fb=false, 15 dB 处于超瑞利分辨率门限附近，检验中位单次 RMSE 与离群率（远优于旧 ESPRIT 100% 离群 / 170 Hz）
            med_rmse_es_16_15 = median(sqrt(mean(err_es_16_15.^2, 2)));
            med_rmse_rm_16_15 = median(sqrt(mean(err_rm_16_15.^2, 2)));
            out_es_16_15 = mean(max(abs(err_es_16_15), [], 2) > 10);
            rmse_rm_20fb_15 = sqrt(mean(err_rm_20fb_15(:).^2));
            rmse_es_20fb_15 = sqrt(mean(err_es_20fb_15(:).^2));
            rmse_rm_16_20 = sqrt(mean(err_rm_16_20(:).^2));
            rmse_es_16_20 = sqrt(mean(err_es_16_20(:).^2));

            testCase.verifyLessThan(med_rmse_es_16_15, 3.5, ...
                sprintf('UAV 4频 15 dB (M=16, fb=false) ESPRIT 中位单次 RMSE 应 < 3.5 Hz (实际 %.2f Hz)', med_rmse_es_16_15));
            testCase.verifyLessThan(med_rmse_rm_16_15, 3.5, ...
                sprintf('UAV 4频 15 dB (M=16, fb=false) Root-MUSIC 中位单次 RMSE 应 < 3.5 Hz (实际 %.2f Hz)', med_rmse_rm_16_15));
            testCase.verifyLessThanOrEqual(out_es_16_15, 0.25, ...
                sprintf('UAV 4频 15 dB (M=16, fb=false) ESPRIT 离群率应 <= 25%% (实际 %.1f%%)', 100*out_es_16_15));
            testCase.verifyLessThan(rmse_es_20fb_15, 2.5, ...
                sprintf('UAV 4频 15 dB (M=20, fb=true) ESPRIT RMSE 应 < 2.5 Hz (实际 %.2f Hz)', rmse_es_20fb_15));
            testCase.verifyLessThan(rmse_rm_20fb_15, 2.5, ...
                sprintf('UAV 4频 15 dB (M=20, fb=true) Root-MUSIC RMSE 应 < 2.5 Hz (实际 %.2f Hz)', rmse_rm_20fb_15));
            testCase.verifyLessThan(rmse_es_16_20, 2.0, ...
                sprintf('UAV 4频 20 dB (M=16, fb=false) ESPRIT RMSE 应 < 2.0 Hz (实际 %.2f Hz)', rmse_es_16_20));
            testCase.verifyLessThan(rmse_rm_16_20, 2.0, ...
                sprintf('UAV 4频 20 dB (M=16, fb=false) Root-MUSIC RMSE 应 < 2.0 Hz (实际 %.2f Hz)', rmse_rm_16_20));
            testCase.verifyGreaterThan(fb_diff_max, 1e-4, ...
                'ESPRIT 开启 fb_avg=true 时应响应前后向平滑相关矩阵而非忽略该参数');

            % 3. MUSIC 寻峰回退回归：低维 M=6 双峰合并时不应将多个频率堆叠在同一主峰相邻栅格点
            sub_lowM = freq_subspace(x_80db, 6, K, fs, 4096, false);
            min_gap_hz = min(diff(sub_lowM.f_music_hz));
            testCase.verifyGreaterThan(min_gap_hz, 5.0, ...
                'MUSIC 局部极大值不足 K 个时的回退搜索不得将多频堆在同一主峰相邻栅格上');
        end

        function testMVDRAPESForwardBackwardSafeAndCRLB(testCase)
            % 1. 验证 spec_mvdr_apes(..., true) 在高 SNR 与 UAV 15 dB 场景下均不崩溃且 APES 无偏
            cfg = config_params();
            fs = cfg.fs;
            N = cfg.spec.N_short;
            n = 0:(N - 1);
            rng(202603);
            phi = 2 * pi * rand(1, cfg.uav.K);
            s_uav = zeros(1, N);
            for k = 1:cfg.uav.K
                s_uav = s_uav + cfg.uav.amps(k) * exp(1j * (2 * pi * (cfg.uav.freqs_hz(k) / fs) * n + phi(k)));
            end
            P_s = sum(cfg.uav.amps.^2);
            x_uav = s_uav + sqrt((P_s / 10^(15 / 10)) / 2) * (randn(1, N) + 1j * randn(1, N));

            ma_f = spec_mvdr_apes(x_uav, 16, fs, 4096, false);
            ma_fb = spec_mvdr_apes(x_uav, 16, fs, 4096, true);

            testCase.verifyTrue(all(isfinite(ma_fb.P_mvdr)) && all(ma_fb.P_mvdr > 0), ...
                'fb_avg=true 时 MVDR 谱应全部有限且为正');
            testCase.verifyTrue(all(isfinite(ma_fb.amp_apes)) && all(ma_fb.amp_apes >= 0), ...
                'fb_avg=true 时 APES 幅度谱不得因 Q_hat 非正定而崩溃');
            testCase.verifyEqual(ma_fb.amp_apes, ma_f.amp_apes, 'AbsTol', 1e-12, ...
                'APES 在 fb_avg=true 时应独立采用前向 R_f，严格匹配讲义算法3.7');
            for k = 1:cfg.uav.K
                [~, idx_f] = min(abs(ma_fb.f_hz - cfg.uav.freqs_hz(k)));
                rel_err = abs(ma_fb.amp_apes(idx_f) - cfg.uav.amps(k)) / cfg.uav.amps(k);
                testCase.verifyLessThan(rel_err, 0.20, ...
                    sprintf('UAV 15 dB 下 fb_avg=true 时 APES 对 %.0f Hz 幅度估计应保持稳定无偏', ...
                    cfg.uav.freqs_hz(k)));
            end

            % 2. 验证 calc_error_bound 单音退化与 Kay 闭式 CRLB 严格一致
            A1 = 1.2; sigma2_v = 0.05; N1 = 64; fs1 = 1000;
            [~, var_hz] = calc_error_bound(123.4, A1, 0.5, sigma2_v, N1, fs1);
            snr_lin = (A1^2) / sigma2_v;
            var_kay_hz = (6 / (snr_lin * N1 * (N1^2 - 1))) * (fs1 / (2 * pi))^2;
            testCase.verifyEqual(var_hz, var_kay_hz, 'RelTol', 1e-11, ...
                'calc_error_bound 单音结果应与 Kay 闭式 CRLB 严格一致');
        end
    end
end
