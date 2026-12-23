function files = plot_fig5_aic_mdl(cfg)
% PLOT_FIG5_AIC_MDL 图5：AIC vs MDL 源数估计 300 次统计规律与源数错估对 MUSIC 伪谱的畸变影响
% 布局：上2下1 三面板布局 (18.2 x 12.2 cm)
%   (a) 源数估计正确率与过估率 vs SNR (N=64, M=16, 300次 MC)
%   (b) 源数估计正确率与过估率 vs 观测长度 N (SNR=12 dB, 300次 MC)
%   (c) 源数估错 (欠估 K=2 / 准确 K=4 / 过估 K=7) 对 MUSIC 伪谱的直观畸变对照
% 输出：
%   matlab_sim/figures/fig5_aic_mdl_mismatch.png (600 DPI)
%   matlab_sim/figures/fig5_aic_mdl_mismatch.pdf (矢量 PDF)

    plot_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(plot_dir);
    addpath(root_dir, fullfile(root_dir, 'src'), fullfile(root_dir, 'experiments'), plot_dir);

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end

    mat_path = fullfile(cfg.paths.results, 'exp4_mc_stats.mat');
    if ~exist(mat_path, 'file')
        exp4_mc_stats(cfg);
    end
    d = load(mat_path, 'res');
    r = d.res;

    sty = plot_style();
    c = sty.colors;

    snr_list = r.snr_list(:).';
    N_list   = r.N_list(:).';
    sw       = r.snr_sweep;
    ns       = r.n_sweep;
    om       = r.order_mismatch;

    % 创建画布 (18.2 x 12.2 cm) 与上2下1布局
    fig = sty.create_figure(18.2, 12.2);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % =========================================================================
    % Panel (a): 源数估计正确率 & 过估率 vs SNR (N=64, 300次 MC)
    % =========================================================================
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');

    % 高信噪比强一致对比背景区 (SNR >= 16 dB)
    patch(ax1, [16, 25.8, 25.8, 16], [0, 0, 108, 108], c.bg_green, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    yline(ax1, 100, ':', 'Color', c.gray_light, 'LineWidth', 0.8, 'HandleVisibility', 'off');

    h_mdl = plot(ax1, snr_list, sw.mdl_acc, '-o', 'Color', c.green, ...
        'MarkerFaceColor', c.green, 'MarkerSize', 4.6, 'LineWidth', sty.lw.hero, ...
        'DisplayName', 'MDL 正确率 (K_{est}=4)');
    h_aic = plot(ax1, snr_list, sw.aic_acc, '-s', 'Color', c.vermilion, ...
        'MarkerFaceColor', c.vermilion, 'MarkerSize', 4.4, 'LineWidth', sty.lw.main, ...
        'DisplayName', 'AIC 正确率 (K_{est}=4)');
    h_aic_ov = plot(ax1, snr_list, sw.aic_over, '--^', 'Color', c.vermilion, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', sty.lw.secondary, ...
        'DisplayName', 'AIC 过估率 (K_{est}>4)');
    h_mdl_ov = plot(ax1, snr_list, sw.mdl_over, '--v', 'Color', c.green, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', sty.lw.secondary, ...
        'DisplayName', 'MDL 过估率 (K_{est}>4)');

    % 高 SNR 区关键结论简标（避开全部数据线）
    [~, i22] = min(abs(snr_list - 22));
    text(ax1, 20.8, 84, sprintf('MDL %.0f%%\n强一致', sw.mdl_acc(i22)), ...
        'FontSize', 7.3, 'FontWeight', 'bold', 'Color', c.green, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    text(ax1, 20.8, 45, sprintf('AIC 过估 ~%.0f%%', sw.aic_over(i22)), ...
        'FontSize', 7.2, 'Color', c.vermilion, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    xlim(ax1, [min(snr_list) - 0.8, max(snr_list) + 0.8]);
    ylim(ax1, [0, 108]);
    xticks(ax1, -5:5:25);
    yticks(ax1, 0:20:100);
    xlabel(ax1, '信噪比 SNR (dB)');
    ylabel(ax1, '统计概率 (%)');
    sty.apply_axes_style(ax1, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax1, '(a)', sprintf('源数估计正确率 vs SNR（N=64, %d次MC）', r.N_trials));

    lgd1 = legend(ax1, [h_mdl, h_aic, h_aic_ov, h_mdl_ov], 'Location', 'northwest');
    sty.style_legend(lgd1, 'FontSize', 7.4);

    % =========================================================================
    % Panel (b): 源数估计正确率 & 过估率 vs 观测长度 N (SNR=12 dB, 300次 MC)
    % =========================================================================
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');

    % 短快拍门限失效带 (N=32 附近)
    patch(ax2, [26, 40, 40, 26], [0, 0, 108, 108], c.bg_warm, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');
    yline(ax2, 100, ':', 'Color', c.gray_light, 'LineWidth', 0.8, 'HandleVisibility', 'off');

    plot(ax2, N_list, ns.mdl_acc, '-o', 'Color', c.green, ...
        'MarkerFaceColor', c.green, 'MarkerSize', 4.8, 'LineWidth', sty.lw.hero);
    plot(ax2, N_list, ns.aic_acc, '-s', 'Color', c.vermilion, ...
        'MarkerFaceColor', c.vermilion, 'MarkerSize', 4.5, 'LineWidth', sty.lw.main);
    plot(ax2, N_list, ns.aic_over, '--^', 'Color', c.vermilion, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', sty.lw.secondary);
    plot(ax2, N_list, ns.mdl_over, '--v', 'Color', c.green, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', sty.lw.secondary);

    % 末端数值直标（清晰呈现 N 增大时 MDL 逼近 100% 而 AIC 停滞）
    text(ax2, N_list(end) - 2, ns.mdl_acc(end) - 6.5, sprintf('MDL: %.1f%%', ns.mdl_acc(end)), ...
        'FontSize', 7.4, 'FontWeight', 'bold', 'Color', c.green, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    text(ax2, N_list(end) - 2, ns.aic_acc(end) + 4.0, sprintf('AIC: %.1f%%', ns.aic_acc(end)), ...
        'FontSize', 7.4, 'FontWeight', 'bold', 'Color', c.vermilion, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    text(ax2, N_list(end) - 2, ns.aic_over(end) - 4.5, sprintf('AIC过估: %.1f%%', ns.aic_over(end)), ...
        'FontSize', 7.1, 'Color', c.vermilion, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

    % 标注 N=32 短观测欠估区（且明示自适应子空间维数 M=10）
    text(ax2, 33.5, 86, {'短快拍', '欠估区', '(M=10)'}, 'FontSize', 6.9, 'Color', c.red, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    xlim(ax2, [26, 134]);
    ylim(ax2, [0, 108]);
    xticks(ax2, N_list);
    yticks(ax2, 0:20:100);
    xlabel(ax2, '观测数据长度 N (点)');
    ylabel(ax2, '统计概率 (%)');
    sty.apply_axes_style(ax2, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax2, '(b)', sprintf('源数估计正确率 vs 数据长度 N（SNR=%d dB）', r.snr_fixed_db));

    % =========================================================================
    % Panel (c): 源数估错 (K=2 欠估 / K=4 准确 / K=7 过估) 对 MUSIC 伪谱的畸变对照
    % =========================================================================
    ax3 = nexttile(tl, 3, [1, 2]);
    hold(ax3, 'on');

    f_om = om.f_hz(:).';
    freqs_true = om.freqs_true(:).';
    y_min_c = -48;
    y_max_c = 22.0;

    % 真值 4 频垂直参考虚线
    for k = 1:numel(freqs_true)
        xline(ax3, freqs_true(k), ':', 'Color', c.gray_mid, 'LineWidth', 0.9, 'HandleVisibility', 'off');
    end

    % 3 条对比曲线（先画干扰/错估，最后画准确 K=4 居于视觉最上层）
    h_k7 = plot(ax3, f_om, max(om.P_music_K7_db, y_min_c), '-.', 'Color', c.amber, ...
        'LineWidth', sty.lw.main, 'DisplayName', '过估 K_{est} = 7（产生虚假伪峰）');
    h_k2 = plot(ax3, f_om, max(om.P_music_K2_db, y_min_c), '--', 'Color', c.red, ...
        'LineWidth', sty.lw.main, 'DisplayName', '欠估 K_{est} = 2（漏检与双峰合并）');
    h_k4 = plot(ax3, f_om, max(om.P_music_K4_db, y_min_c), '-', 'Color', c.blue, ...
        'LineWidth', sty.lw.hero, 'DisplayName', '准确 K_{est} = 4（锐利准确分辨4峰）');

    % 顶部标注 4 个真值频点（位于 0 dB 峰顶上方、顶部图例下方，零碰撞）
    text(ax3, -100, 1.2, '-100 Hz', 'FontSize', sty.fs.small, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax3, 40, 1.2, '40 Hz', 'FontSize', sty.fs.small, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax3, 185.5, 1.2, '180 / 191 Hz', 'FontSize', sty.fs.small, 'Color', c.navy, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    % 动态定位 K=7 最显著的虚假伪峰（远离全部 4 个真实频率 >= 18 Hz 且在显示范围内）
    in_view = (f_om >= -195) & (f_om <= 245);
    far_true = true(size(f_om));
    for k = 1:numel(freqs_true)
        far_true = far_true & (abs(f_om - freqs_true(k)) >= 18);
    end
    cand_mask = in_view & far_true;
    P7_cand = om.P_music_K7_db;
    P7_cand(~cand_mask) = -Inf;
    [pk7_val, pk7_idx] = max(P7_cand);
    f_spurious = f_om(pk7_idx);

    if isfinite(pk7_val) && pk7_val > -36
        plot(ax3, f_spurious, pk7_val, 'v', 'Color', c.amber, 'MarkerFaceColor', c.amber, ...
            'MarkerSize', 5.4, 'HandleVisibility', 'off');
        % 居中置于虚假伪峰正上方，天然避开 -100 Hz 右侧的 K=2 漏检标注
        tx_s = max(min(f_spurious, 210), -160);
        ty_s = min(pk7_val + 4.5, -6.0);
        text(ax3, tx_s, ty_s, {'过估虚假伪峰', sprintf('(%.0f Hz)', f_spurious)}, ...
            'FontSize', 7.2, 'FontWeight', 'bold', 'Color', [0.72, 0.48, 0.0], ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end

    % 标出 K=2 欠估在 -100 Hz 处的漏检凹陷（文字放于 -100 Hz 右侧宽阔留白区，零冲突）
    [~, idx_m100] = min(abs(f_om - (-100)));
    y_k2_m100 = max(om.P_music_K2_db(idx_m100), y_min_c + 2);
    plot(ax3, -100, y_k2_m100, 'o', 'Color', c.red, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 5.4, 'LineWidth', 1.3, 'HandleVisibility', 'off');
    plot(ax3, [-95, -78], [y_k2_m100, y_k2_m100 + 7.5], '-', 'Color', c.red, ...
        'LineWidth', 0.85, 'HandleVisibility', 'off');
    text(ax3, -76, y_k2_m100 + 8.0, {'欠估 K=2:', '漏检 -100 Hz'}, ...
        'FontSize', 7.2, 'FontWeight', 'bold', 'Color', c.red, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');

    % 标出 K=2 在 180/191 Hz 的融合单峰（放于 208 Hz 右侧空白区）
    text(ax3, 208, -10, {'欠估 K=2:', '180/191 双峰合并'}, ...
        'FontSize', 7.2, 'FontWeight', 'bold', 'Color', c.red, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

    xlim(ax3, [-200, 250]);
    ylim(ax3, [y_min_c, y_max_c]);
    xticks(ax3, -200:50:250);
    yticks(ax3, -40:10:0);
    xlabel(ax3, '多普勒频率 (Hz)');
    ylabel(ax3, '归一化 MUSIC 伪谱 (dB)');
    sty.apply_axes_style(ax3, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax3, '(c)', sprintf('源数估错对 MUSIC 伪谱的畸变影响（SNR=15 dB, N=64；该样本 AIC=%d, MDL=%d）', ...
        om.K_aic_sample, om.K_mdl_sample));

    % 顶部纯白留白带放置单行无框图例，彻底避开所有底部与中部曲线
    lgd3 = legend(ax3, [h_k4, h_k2, h_k7], 'Orientation', 'horizontal', ...
        'NumColumns', 3, 'Location', 'north');
    sty.style_legend(lgd3, 'FontSize', 7.5);

    % 导出 600 DPI PNG 与矢量 PDF（文件名严格对齐 #7）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig5_aic_mdl_mismatch', true);
    fprintf('[FIG5] 已导出: %s 与 %s\n', files.png, files.pdf);
end
