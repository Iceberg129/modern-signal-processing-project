function files = plot_fig4_highres(cfg)
% PLOT_FIG4_HIGHRES 图4：短时观测（N=64）七种算法超瑞利分辨与 APES 无偏幅度还原
% 布局：上1下2 非对称主次三面板布局 (18.5 x 12.8 cm)
%   (a) 全频带七种高分辨谱/频率估计算法对比 ([-250, 250] Hz，MWF 滤波后 N=64 短数据)
%   (b) 近邻双频 [180, 191] Hz 超瑞利局部放大 (标注 Δf=11 Hz < 瑞利限 15.625 Hz)
%   (c) 4 频点真实幅度还原对比（APES 无偏 vs MVDR 向下偏置 vs MUSIC 归一化伪谱峰高）
% 输出：
%   matlab_sim/figures/fig4_highres_spec.png (600 DPI)
%   matlab_sim/figures/fig4_highres_spec.pdf (矢量 PDF)

    plot_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(plot_dir);
    addpath(root_dir, fullfile(root_dir, 'src'), fullfile(root_dir, 'experiments'), plot_dir);

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end

    % 加载实验 3 数据（缺失则自动触发仿真）
    mat_path = fullfile(cfg.paths.results, 'exp3_highres_spec.mat');
    if ~exist(mat_path, 'file')
        exp3_highres_spec(cfg);
    end
    d = load(mat_path, 'res');
    r = d.res;

    sty = plot_style();
    c = sty.colors;

    f_hz       = r.f_hz(:).';
    freqs_true = r.freqs_true(:).';
    amps_true  = r.amps_true(:).';
    rayleigh   = r.rayleigh_hz;
    sf         = r.spec_filt;
    am         = r.amp_mc100;

    % 创建出版级画布 (18.5 x 12.8 cm) 与上1下2网格
    fig = sty.create_figure(18.5, 12.8);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % =========================================================================
    % Panel (a): 全频带七种算法高分辨谱与离散频估对比（跨两列主图）
    % =========================================================================
    ax1 = nexttile(tl, 1, [1, 2]);
    hold(ax1, 'on');

    y_min_a = -56;
    y_max_a = 31.0;
    y_sep_a = -42;

    % 高亮近邻双频放大区 [165, 208] Hz（引导视线至子图 b）
    patch(ax1, [165, 208, 208, 165], [y_min_a, y_min_a, y_max_a, y_max_a], ...
        c.bg_blue, 'EdgeColor', [0.70, 0.82, 0.92], 'LineWidth', 0.7, ...
        'LineStyle', '-', 'HandleVisibility', 'off');

    % 底部离散频估导轨微弱分隔线
    yline(ax1, y_sep_a, '-', 'Color', c.gray_light, 'LineWidth', 0.7, 'HandleVisibility', 'off');

    % 4 个真实频率垂直参考虚线
    for k = 1:numel(freqs_true)
        xline(ax1, freqs_true(k), ':', 'Color', c.gray_mid, 'LineWidth', 0.85, 'HandleVisibility', 'off');
    end

    % 裁剪频谱曲线至主展示区上方（避免深入底部离散频估条带）
    clip_spec = @(y) max(y, y_sep_a + 1.0);

    % 5 条连续谱曲线（层级分明：背景经典谱弱化，核心高分辨法突出）
    h_welch = plot(ax1, f_hz, clip_spec(sf.S_welch_db), '--', 'Color', c.gray_mid, ...
        'LineWidth', sty.lw.secondary, 'DisplayName', 'Welch 周期图');
    h_ar    = plot(ax1, f_hz, clip_spec(sf.S_ar_db), '-.', 'Color', c.amber, ...
        'LineWidth', sty.lw.secondary, 'DisplayName', sprintf('AR(%d)', r.ar_order));
    h_mvdr  = plot(ax1, f_hz, clip_spec(sf.P_mvdr_db), ':', 'Color', c.vermilion, ...
        'LineWidth', sty.lw.main, 'DisplayName', 'MVDR (Capon)');
    h_apes  = plot(ax1, f_hz, clip_spec(sf.amp_apes_db), '-', 'Color', c.blue, ...
        'LineWidth', sty.lw.main, 'DisplayName', 'APES 谱');
    h_music = plot(ax1, f_hz, clip_spec(sf.P_music_db), '-', 'Color', c.violet, ...
        'LineWidth', sty.lw.hero, 'DisplayName', 'MUSIC 伪谱');

    % 底部导轨绘制 2 种无栅格离散频估（Root-MUSIC 与 TLS-ESPRIT）
    y_rm_top = -45.5;
    y_es_top = -51.0;
    for k = 1:numel(sf.f_rootmusic_hz)
        plot(ax1, [sf.f_rootmusic_hz(k), sf.f_rootmusic_hz(k)], [y_min_a, y_rm_top], ...
            '-', 'Color', c.navy, 'LineWidth', 1.1, 'HandleVisibility', 'off');
        plot(ax1, [sf.f_esprit_hz(k), sf.f_esprit_hz(k)], [y_min_a, y_es_top], ...
            '-', 'Color', c.green, 'LineWidth', 1.1, 'HandleVisibility', 'off');
    end
    h_rm = plot(ax1, sf.f_rootmusic_hz, repmat(y_rm_top, 1, numel(sf.f_rootmusic_hz)), ...
        'o', 'Color', c.navy, 'MarkerFaceColor', c.navy, 'MarkerSize', 4.6, ...
        'LineStyle', 'none', 'DisplayName', 'Root-MUSIC');
    h_es = plot(ax1, sf.f_esprit_hz, repmat(y_es_top, 1, numel(sf.f_esprit_hz)), ...
        '^', 'Color', c.green, 'MarkerFaceColor', c.green, 'MarkerSize', 4.6, ...
        'LineStyle', 'none', 'DisplayName', 'TLS-ESPRIT');

    % 顶部真值频率简标（置于 0 dB 峰顶上方、顶部双行图例下方，零碰撞）
    text(ax1, -100, 1.2, '-100 Hz', 'FontSize', sty.fs.small, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax1, 40, 1.2, '40 Hz (机身)', 'FontSize', sty.fs.small, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax1, 186.5, 1.2, '180/191 Hz → (b)', 'FontSize', sty.fs.small, ...
        'Color', c.navy, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    % 底部导轨说明标签
    text(ax1, -244, -48.5, '无栅格频估', 'FontSize', sty.fs.small, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

    xlim(ax1, [-250, 250]);
    ylim(ax1, [y_min_a, y_max_a]);
    xticks(ax1, -250:50:250);
    yticks(ax1, [-40, -30, -20, -10, 0]);
    xlabel(ax1, '多普勒频率 (Hz)');
    ylabel(ax1, '归一化谱幅度 (dB)');
    sty.apply_axes_style(ax1, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax1, '(a)', sprintf('全频带七种算法谱图对比（MWF滤波后 N=%d，SINR=%.1f dB）', ...
        r.N_short, r.sinr_short_filt_db));

    % 顶部留白带双行水平无框图例，彻底远离全部 0 dB 谱峰与频率标签
    lgd1 = legend(ax1, [h_welch, h_ar, h_mvdr, h_apes, h_music, h_rm, h_es], ...
        'Orientation', 'horizontal', 'NumColumns', 4, 'Location', 'north');
    sty.style_legend(lgd1, 'FontSize', 7.4);

    % =========================================================================
    % Panel (b): 近邻双频 [180, 191] Hz 超瑞利局部放大
    % =========================================================================
    ax2 = nexttile(tl, 3);
    hold(ax2, 'on');

    y_min_b = -42;
    y_max_b = 7.5;
    y_sep_b = -32;

    % 底部离散频估分隔线
    yline(ax2, y_sep_b, '-', 'Color', c.gray_light, 'LineWidth', 0.7, 'HandleVisibility', 'off');

    % 真值 180 / 191 Hz 垂直参考线
    xline(ax2, 180, ':', 'Color', c.dark, 'LineWidth', 0.95, 'HandleVisibility', 'off');
    xline(ax2, 191, ':', 'Color', c.dark, 'LineWidth', 0.95, 'HandleVisibility', 'off');

    % 仅取放大区数据绘制
    mask_z = (f_hz >= 162) & (f_hz <= 212);
    fz = f_hz(mask_z);
    clip_b = @(y) max(y(mask_z), y_sep_b + 0.8);

    plot(ax2, fz, clip_b(sf.S_welch_db), '--', 'Color', c.gray_mid, 'LineWidth', sty.lw.secondary);
    plot(ax2, fz, clip_b(sf.S_ar_db), '-.', 'Color', c.amber, 'LineWidth', sty.lw.secondary);
    plot(ax2, fz, clip_b(sf.P_mvdr_db), ':', 'Color', c.vermilion, 'LineWidth', sty.lw.main);
    plot(ax2, fz, clip_b(sf.amp_apes_db), '-', 'Color', c.blue, 'LineWidth', sty.lw.main);
    plot(ax2, fz, clip_b(sf.P_music_db), '-', 'Color', c.violet, 'LineWidth', sty.lw.hero);

    % 局部放大区 Root-MUSIC 与 TLS-ESPRIT 精确离散点
    f_rm_pair = sf.f_rootmusic_hz(2:3);
    f_es_pair = sf.f_esprit_hz(2:3);
    y_rm_b = -35.0;
    y_es_b = -38.8;
    for ii = 1:2
        plot(ax2, [f_rm_pair(ii), f_rm_pair(ii)], [y_min_b, y_rm_b], '-', 'Color', c.navy, 'LineWidth', 1.2);
        plot(ax2, [f_es_pair(ii), f_es_pair(ii)], [y_min_b, y_es_b], '-', 'Color', c.green, 'LineWidth', 1.2);
    end
    plot(ax2, f_rm_pair, [y_rm_b, y_rm_b], 'o', 'Color', c.navy, 'MarkerFaceColor', c.navy, 'MarkerSize', 4.8);
    plot(ax2, f_es_pair, [y_es_b, y_es_b], '^', 'Color', c.green, 'MarkerFaceColor', c.green, 'MarkerSize', 4.8);

    % 顶部标注双峰间距 Δf = 11 Hz
    y_cal = 3.2;
    plot(ax2, [180, 191], [y_cal, y_cal], '-', 'Color', c.dark, 'LineWidth', 1.1);
    plot(ax2, [180, 180], [y_cal - 1.1, y_cal + 1.1], '-', 'Color', c.dark, 'LineWidth', 1.1);
    plot(ax2, [191, 191], [y_cal - 1.1, y_cal + 1.1], '-', 'Color', c.dark, 'LineWidth', 1.1);
    text(ax2, 185.5, y_cal + 1.4, '\Deltaf = 11.0 Hz', 'FontSize', sty.fs.small, ...
        'FontWeight', 'bold', 'Color', c.dark, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    % 左下干净留白区标尺：瑞利分辨限 Δf_Rayleigh = 15.625 Hz（1:1 真实坐标等比例，完全避开上方曲线！）
    x_r0 = 163.0;
    x_r1 = x_r0 + rayleigh; % 178.625 Hz
    y_ray = -26.5;
    plot(ax2, [x_r0, x_r1], [y_ray, y_ray], '-', 'Color', c.red, 'LineWidth', 1.3);
    plot(ax2, [x_r0, x_r0], [y_ray - 1.2, y_ray + 1.2], '-', 'Color', c.red, 'LineWidth', 1.2);
    plot(ax2, [x_r1, x_r1], [y_ray - 1.2, y_ray + 1.2], '-', 'Color', c.red, 'LineWidth', 1.2);
    text(ax2, 0.5 * (x_r0 + x_r1), y_ray - 1.5, sprintf('瑞利限 %.3f Hz', rayleigh), ...
        'FontSize', 7.1, 'Color', c.red, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

    % 底部紧凑实测频点说明（放置于左下留白区）
    text(ax2, 163.5, -35.0, sprintf('RM: %.1f / %.1f', f_rm_pair(1), f_rm_pair(2)), ...
        'FontSize', 7.2, 'Color', c.navy, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(ax2, 163.5, -38.8, sprintf('ES: %.1f / %.1f', f_es_pair(1), f_es_pair(2)), ...
        'FontSize', 7.2, 'Color', c.green, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

    % 右上宽裕纯白区简洁标注 Welch 单峰融合现象（完全零压线）
    text(ax2, 210.2, 0.8, {'Welch 融合', '为单峰'}, 'FontSize', 7.2, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    xlim(ax2, [162, 211]);
    ylim(ax2, [y_min_b, y_max_b]);
    xticks(ax2, [165, 170, 180, 191, 200, 210]);
    yticks(ax2, [-30, -20, -10, 0]);
    xlabel(ax2, '多普勒频率 (Hz)');
    ylabel(ax2, '归一化谱幅度 (dB)');
    sty.apply_axes_style(ax2, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax2, '(b)', '近邻双频 [180, 191] Hz 超瑞利局部放大');

    % =========================================================================
    % Panel (c): APES vs MVDR vs MUSIC 峰高真实幅度还原对比（含真值基准线与相对误差）
    % =========================================================================
    ax3 = nexttile(tl, 4);
    hold(ax3, 'on');

    K = numel(freqs_true);
    x_pos = 1:K;
    bw = 0.23;

    % 使用 100 次 MC 统计均值 ± 1 SD 呈现理论无偏性 vs 负偏置，附 MUSIC 归一化伪谱峰高对照
    apes_m = am.apes_mean(:).';
    apes_s = am.apes_std(:).';
    apes_e = am.apes_rel_err_pct(:).';
    mvdr_m = am.mvdr_mean(:).';
    mvdr_s = am.mvdr_std(:).';
    mvdr_e = am.mvdr_rel_err_pct(:).';
    mus_pk = sf.music_peak_norm(:).';

    % 3 组柱体坐标
    x1 = x_pos - bw - 0.02;
    x2 = x_pos;
    x3 = x_pos + bw + 0.02;

    b1 = bar(ax3, x1, apes_m, 'BarWidth', bw / 0.85, 'FaceColor', c.blue, ...
        'EdgeColor', c.dark, 'LineWidth', 0.65, 'DisplayName', 'APES (100次均值±SD)');
    b2 = bar(ax3, x2, mvdr_m, 'BarWidth', bw / 0.85, 'FaceColor', c.vermilion, ...
        'EdgeColor', c.dark, 'LineWidth', 0.65, 'DisplayName', 'MVDR (100次均值±SD)');
    b3 = bar(ax3, x3, mus_pk, 'BarWidth', bw / 0.85, 'FaceColor', [0.80, 0.73, 0.86], ...
        'EdgeColor', c.violet, 'LineWidth', 0.85, 'DisplayName', 'MUSIC 伪谱峰高(归一化)');

    % 误差棒 (±1 SD)
    errorbar(ax3, x1, apes_m, apes_s, 'LineStyle', 'none', 'Color', c.dark, ...
        'LineWidth', 0.95, 'CapSize', 3.0, 'HandleVisibility', 'off');
    errorbar(ax3, x2, mvdr_m, mvdr_s, 'LineStyle', 'none', 'Color', c.dark, ...
        'LineWidth', 0.95, 'CapSize', 3.0, 'HandleVisibility', 'off');

    % 逐频点真值幅度水平基准线 + 误差标注（动态计算高度，确保零碰撞）
    h_truth = [];
    for k = 1:K
        ht = plot(ax3, [x_pos(k) - 0.40, x_pos(k) + 0.40], [amps_true(k), amps_true(k)], ...
            '--', 'Color', c.dark, 'LineWidth', 1.35, 'DisplayName', '真实幅度基准');
        if k == 1
            h_truth = ht;
        else
            ht.HandleVisibility = 'off';
        end

        % APES 相对误差标注（位于 APES 误差棒与真值线上方）
        y_top1 = max(apes_m(k) + apes_s(k), amps_true(k)) + 0.03;
        text(ax3, x1(k) - 0.02, y_top1, sprintf('%+.1f%%', apes_e(k)), ...
            'FontSize', 7.0, 'FontWeight', 'bold', 'Color', c.navy, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

        % MVDR 相对误差标注（标在 MVDR 柱内上方或柱顶清晰区，突出 -25%~-40% 负偏）
        if mvdr_m(k) >= 0.30
            text(ax3, x2(k), 0.5 * mvdr_m(k), sprintf('%+.0f%%', mvdr_e(k)), ...
                'FontSize', 7.0, 'FontWeight', 'bold', 'Color', 'w', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        else
            text(ax3, x2(k), mvdr_m(k) + mvdr_s(k) + 0.02, sprintf('%+.0f%%', mvdr_e(k)), ...
                'FontSize', 7.0, 'FontWeight', 'bold', 'Color', c.vermilion, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        % 若 MUSIC 归一化伪谱峰高极小 (<0.04)，标微字提示其伪谱失真特性而非缺绘
        if mus_pk(k) < 0.04
            text(ax3, x3(k), mus_pk(k) + 0.03, '≈0', 'FontSize', 6.8, ...
                'Color', c.violet, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
    end

    % 动态设定 y 轴上限，给上方双行图例留出宽裕无遮挡留白（避开 40 Hz 顶部 +0.1% 标注）
    y_data_max = max([amps_true, apes_m + apes_s, mus_pk]);
    ylim(ax3, [0, max(1.56, y_data_max + 0.48)]);
    xlim(ax3, [0.48, K + 0.52]);
    xticks(ax3, x_pos);
    xticklabels(ax3, {'40 Hz\newline(A=1.00)', '180 Hz\newline(A=0.75)', ...
        '191 Hz\newline(A=0.65)', '-100 Hz\newline(A=0.55)'});
    yticks(ax3, 0:0.25:1.25);
    ylabel(ax3, '信号线性幅度');
    sty.apply_axes_style(ax3, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax3, '(c)', '真实幅度还原（APES 无偏 vs MVDR 负偏）');

    lgd3 = legend(ax3, [h_truth, b1, b2, b3], 'NumColumns', 2, 'Location', 'north');
    sty.style_legend(lgd3, 'FontSize', 7.2);

    % 导出 600 DPI PNG 与矢量 PDF（文件名严格对齐 #7）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig4_highres_spec', true);
    fprintf('[FIG4] 已导出: %s 与 %s\n', files.png, files.pdf);
end
