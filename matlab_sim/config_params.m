function cfg = config_params()
% CONFIG_PARAMS 统一配置《现代信号处理》课程仿真全部参数
% 所有核心算法严格对应课程第1-4章PPT公式，仅物理回波与理论误差界参考经典文献。

    % 固定随机数种子，确保全部仿真结果与图表可完全复现
    cfg.seed = 20261223;

    % -------------------- 1. 采样与正交解调参数（第1章） --------------------
    cfg.fs = 1000;                  % 基带观测采样率 (Hz)
    cfg.decim = 4;                  % 数字正交解调抽取倍数
    cfg.fs_if = cfg.fs * cfg.decim; % 高频模拟采样率 = 4000 Hz
    cfg.fc = 1000;                  % 信号载波频率 (Hz)，对应数字角频率 pi/2
    cfg.ddc_fir_order = 64;         % 数字正交解调低通FIR滤波器阶数（偶数，线性相位）
    cfg.ddc_cutoff = 0.20;          % 低通归一化截止频率 (相对于 fs_if/2)
    cfg.cfo_demo_hz = 12;           % 载波频偏演示值 (Hz)
    cfg.cpo_demo_rad = 0.6;         % 载波初始相偏演示值 (rad)

    % -------------------- 2. 低空目标多频特征参数 --------------------
    % 旋翼无人机目标：机身低速多普勒 + 旋翼高速旋转产生的近邻与镜像边带
    % 特别设计 180 Hz 与 191 Hz（间距 11 Hz < 1000/64 = 15.625 Hz），突破64点经典谱分辨极限
    cfg.uav.freqs_hz = [40, 180, 191, -100];      % 4个特征频率 (Hz)
    cfg.uav.amps     = [1.00, 0.75, 0.65, 0.55];  % 4个分量的真实幅度（检验APES幅度还原）
    cfg.uav.K        = numel(cfg.uav.freqs_hz);

    % 飞鸟对照目标：机身低速多普勒 + 集中在低频的微弱扇翅边带（无高频强旋翼边带）
    cfg.bird.freqs_hz = [35, 46, 24];             % 3个特征频率 (Hz)
    cfg.bird.amps     = [0.90, 0.28, 0.25];       % 真实幅度
    cfg.bird.K        = numel(cfg.bird.freqs_hz);

    % -------------------- 3. 强相关地物背景干扰参数（第2章 AR 模型） --------------------
    % 3阶平稳复/实AR模型，极点靠近单位圆零频附近，模拟树木/建筑慢变强地物背景干扰
    p1 = 0.94;
    p2 = 0.92 * exp(1j * 2 * pi * (12 / cfg.fs));
    p3 = conj(p2);
    cfg.clutter.ar_a = real(poly([p1, p2, p3]));  % [1, a1, a2, a3]
    cfg.clutter.csr_db = 25;                      % 背景干扰与有用信号功率比 (dB)
    cfg.clutter.snr_db_default = 15;              % 有用信号与白噪声功率比 (dB)

    % 干扰传播信道（联系参考输入 u(n) 与主观测背景干扰，有效阶数=4）
    cfg.clutter.channel_h = [1.0, 0.65*exp(1j*0.4), -0.35*exp(-1j*0.7), 0.20*exp(1j*1.1)].';
    cfg.clutter.ref_snr_db = 35;                  % 参考通道自身观测热噪声信噪比 (dB)

    % -------------------- 4. 杂波抑制滤波参数（第4章） --------------------
    cfg.filt.N_long = 1024;          % 实验1与实验2学习曲线观测点数
    cfg.filt.M_adapt = 8;            % 自适应滤波抽头数（学习曲线对比）
    cfg.filt.M_high = 16;            % 高阶抽头数（小样本下对比全秩维纳 vs 降秩多级维纳）
    cfg.filt.N_small_list = [20, 28, 40, 64, 128]; % 小样本长度扫描列表
    % 注：csr=25dB, M=8 时参考通道 R_uu 的 lambda_max ≈ 2324, 2/lambda_max ≈ 8.61e-4, 2/(3*tr(R)) ≈ 2.82e-4
    % 以下步长严格满足第4章P36/P51收敛稳定界，并经100次蒙特卡洛校准（UAV与Bird均0发散）
    cfg.filt.sd_mu = 3.5e-4;         % 最陡下降法 SD 步长（满足 0 < mu < 2/lambda_max）
    cfg.filt.lms_mu = 1.2e-4;        % 定步长 LMS 步长（满足实用均方稳定界）
    cfg.filt.nlms_mu = 0.25;         % 归一化 NLMS 步长
    cfg.filt.nlms_eps = 1e-6;        % 归一化 NLMS 稳定项
    cfg.filt.vss_alpha = 0.97;       % 变步长 VSS-LMS 遗忘因子（PPT 4.4.5节）
    cfg.filt.vss_gamma = 5e-7;       % 变步长 VSS-LMS 误差调节系数
    cfg.filt.vss_mu_max = 2.0e-4;    % 变步长上限（保证收敛稳定）
    cfg.filt.vss_mu_min = 2.0e-5;    % 变步长下限
    cfg.filt.leaky_alpha = 1.5;      % 泄漏 LMS 泄漏因子（PPT 4.4.5节，展示正则化偏差折中）
    cfg.filt.lp_order = 3;           % 单通道线性预测白化滤波器阶数（匹配AR(3)杂波阶数，PPT 4.6节）
    cfg.filt.lp_order_alt = 6;       % 过阶线性预测对照阶数（供实验2展示过阶目标对消畸变）
    cfg.filt.N_mc_learn = 100;       % 学习曲线集总平均重复次数

    % -------------------- 5. 高分辨频率估计参数（第3章） --------------------
    cfg.spec.N_short = 64;           % 短时间观测点数（瑞利分辨率 15.625 Hz）
    cfg.spec.nfft = 4096;            % 频率扫描网格点数
    cfg.spec.welch_win = 32;         % Welch 分段长度
    cfg.spec.welch_overlap = 16;     % Welch 重叠点数（50%）
    cfg.spec.ar_order = 16;          % AR(p) 谱估计阶数
    cfg.spec.M_sub = 16;             % MVDR / APES / MUSIC / Root-MUSIC / ESPRIT 矩阵维数

    % -------------------- 6. 多次重复随机实验参数（实验4） --------------------
    cfg.mc.N_trials = 300;           % 重复随机实验次数
    cfg.mc.snr_db_list = -5:3:25;    % 信噪比扫描范围 (dB)
    cfg.mc.N_list = [32, 48, 64, 96, 128]; % 观测数据长度扫描范围
    cfg.mc.snr_fixed_db = 12;        % 扫描数据长度时固定的信噪比 (dB)
    cfg.mc.target_pair_hz = [180, 191]; % 重点统计误差与分辨能力的近邻双频

    % -------------------- 7. 路径与输出设置 --------------------
    root_dir = fileparts(mfilename('fullpath'));
    cfg.paths.root = root_dir;
    cfg.paths.results = fullfile(root_dir, 'results');
    cfg.paths.figures = fullfile(root_dir, 'figures');
    if ~exist(cfg.paths.results, 'dir'), mkdir(cfg.paths.results); end
    if ~exist(cfg.paths.figures, 'dir'), mkdir(cfg.paths.figures); end
end
