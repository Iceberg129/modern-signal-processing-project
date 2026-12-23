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
            % 核验第1章数字正交解调：无噪单音解调精度与频偏响应
            fs = 1000; decim = 4; fs_if = fs * decim; fc = 1000;
            N_bb = 256; N_if = N_bb * decim;
            n_if = 0:(N_if - 1);
            f0 = 120; A0 = 1.5; phi0 = 0.7;
            s_bb_if = A0 * exp(1j * (2 * pi * (f0 / fs_if) * n_if + phi0));
            x_if = real(s_bb_if .* exp(1j * 2 * pi * (fc / fs_if) * n_if));

            [u_bb, ~, ~, ~] = digital_ddc(x_if, fs_if, fc, decim, 64, 0.22, 0, 0);
            % 避开首尾滤波器瞬态，核对稳态区幅度与频率
            idx = 30:(N_bb - 30);
            s_ref = A0 * exp(1j * (2 * pi * (f0 / fs) * (0:N_bb-1) + phi0));
            rel_err = norm(u_bb(idx) - s_ref(idx)) / norm(s_ref(idx));
            testCase.verifyLessThan(rel_err, 5e-3, '理想数字正交解调复包络相对误差应小于0.5%');

            % 注入载波频偏 +10 Hz，解调后信号频率应偏移 -10 Hz (即 110 Hz)
            cfo = 10;
            [u_cfo, ~, ~, ~] = digital_ddc(x_if, fs_if, fc, decim, 64, 0.22, cfo, 0);
            nfft = 4096;
            f_axis = (-nfft/2 : nfft/2 - 1) * (fs / nfft);
            [~, pk] = max(abs(fftshift(fft(u_cfo(idx), nfft))));
            testCase.verifyEqual(f_axis(pk), f0 - cfo, 'AbsTol', 1.0, '载波频偏引起的基带频移应与第1章公式一致');
        end

        function testMWFMatchesTextbookAndFullWiener(testCase)
            % 1. 复现第4章 4.2.6 & 4.5.7节例题（PPT P27, P99-P102）
            R0 = [1.0997, 0.4997; 0.4997, 1.0997];
            p0 = [0.5270; 0.4458];
            % 由例题 4.2.6 推得期望信号功率 sigma2_d = J_min + p0'*inv(R0)*p0
            w_opt = R0 \ p0;
            sigma2_d = 0.1579 + real(p0' * w_opt);

            res_stats = filter_mwf('stats', R0, p0, sigma2_d, 2);
            testCase.verifyEqual(res_stats.J_min, 0.1579, 'AbsTol', 1e-4, ...
                '算法4.2应精确复现第4章4.5.7节例题最小均方误差0.1579');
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

        function testAdaptiveLMSConvergence(testCase)
            % 验证 LMS / NLMS / 变步长VSS-LMS / 泄漏LMS 收敛性及干扰抑制能力
            cfg = config_params();
            rng(cfg.seed);
            sig = gen_echo_signal(cfg, 1200, 'uav', 25, 15);
            M = 8;

            res_lms  = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'lms',  struct('mu', 1.2e-4));
            res_nlms = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'nlms', struct('mu', 0.25, 'eps', 1e-6));
            res_vss  = filter_wiener_lms(sig.c_ref, sig.d_main, M, 'vss_lms', ...
                struct('alpha', 0.97, 'gamma', 2e-6, 'mu_max', 4e-4, 'mu_min', 3e-5));

            P_in = mean(abs(sig.d_main).^2);
            % 稳态段均方误差应远低于原始强干扰输入功率（抑制至少 15 dB 以上）
            testCase.verifyLessThan(10*log10(mean(res_nlms.mse(end-200:end)) / P_in), -15, ...
                'NLMS 稳态输出功率相比强干扰输入应降低至少15 dB');
            testCase.verifyLessThan(10*log10(mean(res_vss.mse(end-200:end)) / P_in), -15, ...
                '变步长 VSS-LMS 稳态输出功率相比强干扰输入应降低至少15 dB');
            testCase.verifyLessThan(10*log10(mean(res_lms.mse(end-200:end)) / P_in), -10, ...
                '定步长 LMS 稳态输出功率相比强干扰输入应降低至少10 dB');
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
            % 复现第3章 例3.4 / 例3.5 / 例3.6 / 例3.7 / 例3.8
            % 三个复正弦归一化频率 f = [0.10, 0.25, 0.27], SNR = 30 dB, N = 64
            rng(2026);
            N = 64; fs = 1.0; n = 0:(N - 1);
            f_true = [0.10, 0.25, 0.27];
            amps = [1.0, 0.8, 0.6];
            phi = 2 * pi * rand(1, 3);
            s = zeros(1, N);
            for k = 1:3
                s = s + amps(k) * exp(1j * (2 * pi * f_true(k) * n + phi(k)));
            end
            % SNR = 30 dB 白噪声
            sigma2 = 0.001;
            x = s + sqrt(sigma2 / 2) * (randn(1, N) + 1j * randn(1, N));

            % 1. Root-MUSIC & ESPRIT 核对
            sub = freq_subspace(x, 12, 3, fs, 4096, false);
            testCase.verifyEqual(sub.f_rootmusic_hz, f_true, 'AbsTol', 3e-3, ...
                'Root-MUSIC 应准确复现第3章例3.7三频分辨精度');
            testCase.verifyEqual(sub.f_esprit_hz, f_true, 'AbsTol', 3e-3, ...
                'ESPRIT 应准确复现第3章例3.8三频分辨精度');

            % 2. AIC & MDL 信号源个数核对
            sn = est_source_num(sub.R_hat, N - 12 + 1);
            testCase.verifyEqual(sn.K_mdl, 3, '高信噪比下 MDL 应准确估计出3个信号源');
            testCase.verifyEqual(sn.K_aic, 3, '高信噪比下 AIC 应准确估计出3个信号源');

            % 3. APES 幅度无偏性核对
            ma = spec_mvdr_apes(x, 16, fs, 4096, false);
            for k = 1:3
                [~, idx_f] = min(abs(ma.f_hz - f_true(k)));
                amp_err = abs(ma.amp_apes(idx_f) - amps(k)) / amps(k);
                testCase.verifyLessThan(amp_err, 0.08, ...
                    sprintf('APES 对频率 %.2f 的幅度估计相对误差应小于 8%%', f_true(k)));
            end
        end
    end
end
