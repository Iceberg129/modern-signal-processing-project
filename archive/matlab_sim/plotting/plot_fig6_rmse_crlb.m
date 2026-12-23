function files = plot_fig6_rmse_crlb(cfg)
% PLOT_FIG6_RMSE_CRLB 图6：300 次蒙特卡洛高分辨频率估计 RMSE、分辨概率与 CRLB 失效边界
% 布局：上1下2 非对称主次三面板布局 (18.5 x 12.8 cm)
%   (a) 近邻双频 [180, 191] Hz 总体 RMSE vs SNR (对数坐标, 300次均方 CRLB + MUSIC 栅格底限 + 全链路校验点)
%   (b) 近邻双频分辨概率 P_res vs SNR (判据: 两频误差均 < 5.5 Hz, 刻画各算法 SNR 门限)
%   (c) 近邻双频总体 RMSE vs 观测长度 N (SNR=12 dB, 对数坐标, 标注 N=32 失效边界与 CRLB)
% 输出：
%   matlab_sim/figures/fig6_mc_rmse_crlb.png (600 DPI)
%   matlab_sim/figures/fig6_mc_rmse_crlb.pdf (矢量 PDF)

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

    snr_list   = r.snr_list(:).';
    N_list     = r.N_list(:).';
    sw         = r.snr_sweep;
    ns         = r.n_sweep;
    fc         = r.filtered_chain_check;
    grid_floor = r.music_grid_floor_hz;

    % 对数坐标安全正下界
    pos_cl = @(v) max(v, 1e-3);

    % 创建出版级画布 (18.5 x 12.8 cm) 与上1下2网格
    fig = sty.create_figure(18.5, 12.8);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    % =========================================================================
    % Panel (a): 近邻双频总体 RMSE vs SNR (semilogy, 跨两列主图)
    % =========================================================================
    ax1 = nexttile(tl, 1, [1, 2]);
    hold(ax1, 'on');

    y_min_a = 0.032;
    y_max_a = 520;

    % 低 SNR 门限失效带 (SNR <= 10 dB) 与高 SNR 渐近区背景
    patch(ax1, [-6, 10, 10, -6], [y_min_a, y_min_a, y_max_a, y_max_a], ...
        c.bg_warm, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    patch(ax1, [19, 26, 26, 19], [y_min_a, y_min_a, y_max_a, y_max_a], ...
        c.bg_green, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    % MUSIC FFT 栅格量化底限水平参考线
    h_grid = yline(ax1, grid_floor, ':', 'Color', c.gray_mid, 'LineWidth', 1.15, ...
        'DisplayName', sprintf('MUSIC 栅格底限 (%.3f Hz)', grid_floor));

    % 4 种高分辨算法 + 300 次随机相位均方平均 CRLB + 全链路 MWF 滤波后校验散点
    h_ar  = plot(ax1, snr_list, pos_cl(sw.ar.rmse_pair_all), '-.^', 'Color', c.amber, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.6, 'LineWidth', sty.lw.secondary, ...
        'DisplayName', 'AR(16)');
    h_mus = plot(ax1, snr_list, pos_cl(sw.music.rmse_pair_all), '-s', 'Color', c.violet, ...
        'MarkerFaceColor', c.violet, 'MarkerSize', 4.5, 'LineWidth', sty.lw.main, ...
        'DisplayName', 'MUSIC (谱峰搜索)');
    h_rm  = plot(ax1, snr_list, pos_cl(sw.rootmusic.rmse_pair_all), '-o', 'Color', c.blue, ...
        'MarkerFaceColor', c.blue, 'MarkerSize', 4.8, 'LineWidth', sty.lw.hero, ...
        'DisplayName', 'Root-MUSIC (无栅格)');
    h_es  = plot(ax1, snr_list, pos_cl(sw.esprit.rmse_pair_all), '--d', 'Color', c.green, ...
        'MarkerFaceColor', c.green, 'MarkerSize', 4.6, 'LineWidth', sty.lw.main, ...
        'DisplayName', 'TLS-ESPRIT (无栅格)');
    h_crlb = plot(ax1, snr_list, pos_cl(sw.crlb_pair_rmse), '--', 'Color', c.dark, ...
        'LineWidth', 1.8, 'DisplayName', '均方平均 CRLB (300次随机相位)');
    h_fc = plot(ax1, fc.snr_pts, pos_cl(fc.rmse_pair_rootmusic), 'p', 'Color', c.red, ...
        'MarkerFaceColor', c.red, 'MarkerSize', 7.2, 'LineStyle', 'none', ...
        'DisplayName', '全链路 MWF 滤后 Root-MUSIC 校验');

    set(ax1, 'YScale', 'log');
    xlim(ax1, [-6, 26]);
    ylim(ax1, [y_min_a, y_max_a]);
    xticks(ax1, -5:5:25);
    yticks(ax1, [0.1, 1, 10, 100]);
    yticklabels(ax1, {'10^{-1}', '10^{0}', '10^{1}', '10^{2}'});
    xlabel(ax1, '信噪比 SNR (dB)');
    ylabel(ax1, '近邻双频 RMSE (Hz)');
    sty.apply_axes_style(ax1, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax1, '(a)', sprintf('近邻双频 [180, 191] Hz 频率估计 RMSE vs SNR（N=64, %d次MC）', r.N_trials));

    % 分区简洁说明（落于顶部与右侧宽裕留白区，零遮挡、零告警）
    text(ax1, 2.0, 320, '低 SNR 门限失效区（离群与双峰合并）', ...
        'FontSize', 7.4, 'FontWeight', 'bold', 'Color', c.red, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    text(ax1, 22.8, 22, {'渐近有效区', '(逼近 CRLB)'}, ...
        'FontSize', 7.3, 'FontWeight', 'bold', 'Color', c.green, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    text(ax1, 18.2, grid_floor * 1.18, sprintf('MUSIC 栅格底限 %.3f Hz', grid_floor), ...
        'FontSize', 6.9, 'Color', c.gray_dark, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    lgd1 = legend(ax1, [h_rm, h_es, h_mus, h_ar, h_crlb, h_fc, h_grid], ...
        'NumColumns', 2, 'Location', 'southwest');
    sty.style_legend(lgd1, 'FontSize', 7.1);

    % =========================================================================
    % Panel (b): 近邻双频分辨概率 P_res vs SNR
    % =========================================================================
    ax2 = nexttile(tl, 3);
    hold(ax2, 'on');

    % 80% 工程可靠分辨参考线
    yline(ax2, 80, ':', 'Color', c.gray_mid, 'LineWidth', 0.95, 'HandleVisibility', 'off');

    plot(ax2, snr_list, sw.ar.p_res, '-.^', 'Color', c.amber, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.4, 'LineWidth', sty.lw.secondary);
    plot(ax2, snr_list, sw.music.p_res, '-s', 'Color', c.violet, ...
        'MarkerFaceColor', c.violet, 'MarkerSize', 4.4, 'LineWidth', sty.lw.main);
    plot(ax2, snr_list, sw.rootmusic.p_res, '-o', 'Color', c.blue, ...
        'MarkerFaceColor', c.blue, 'MarkerSize', 4.7, 'LineWidth', sty.lw.hero);
    plot(ax2, snr_list, sw.esprit.p_res, '--d', 'Color', c.green, ...
        'MarkerFaceColor', c.green, 'MarkerSize', 4.4, 'LineWidth', sty.lw.main);

    % 动态计算 Root-MUSIC 与 MUSIC 跨越 80% 分辨率门限的线性插值 SNR，并在图中直观标示
    snr_th_rm  = interp_crossing(snr_list, sw.rootmusic.p_res, 80);
    snr_th_mus = interp_crossing(snr_list, sw.music.p_res, 80);
    if isfinite(snr_th_rm)
        plot(ax2, [snr_th_rm, snr_th_rm], [0, 80], ':', 'Color', c.blue, 'LineWidth', 0.95);
        plot(ax2, snr_th_rm, 80, 'o', 'Color', c.blue, 'MarkerFaceColor', 'w', 'MarkerSize', 5.2, 'LineWidth', 1.2);
    end
    if isfinite(snr_th_mus)
        plot(ax2, [snr_th_mus, snr_th_mus], [0, 80], ':', 'Color', c.violet, 'LineWidth', 0.95);
        plot(ax2, snr_th_mus, 80, 's', 'Color', c.violet, 'MarkerFaceColor', 'w', 'MarkerSize', 5.0, 'LineWidth', 1.2);
    end

    text(ax2, -4.5, 83.5, '80% 可靠分辨门限', 'FontSize', 7.2, 'Color', c.gray_dark, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    if isfinite(snr_th_rm) && isfinite(snr_th_mus)
        text(ax2, -4.5, 58, sprintf('Root-MUSIC 门限: %.1f dB\nMUSIC 门限: %.1f dB\n无栅格法提前 %.1f dB', ...
            snr_th_rm, snr_th_mus, snr_th_mus - snr_th_rm), ...
            'FontSize', 7.2, 'Color', c.navy, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end
    text(ax2, 24.8, 12, 'AR(16) 受限于短数据', 'FontSize', 7.1, 'Color', [0.72, 0.48, 0.0], ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    xlim(ax2, [-6, 26]);
    ylim(ax2, [0, 106]);
    xticks(ax2, -5:5:25);
    yticks(ax2, 0:20:100);
    xlabel(ax2, '信噪比 SNR (dB)');
    ylabel(ax2, '双频分辨概率 P_{res} (%)');
    sty.apply_axes_style(ax2, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax2, '(b)', '近邻双频分辨概率 vs SNR（判据误差 < 5.5 Hz）');

    % =========================================================================
    % Panel (c): 近邻双频总体 RMSE vs 观测长度 N (SNR=12 dB, semilogy)
    % =========================================================================
    ax3 = nexttile(tl, 4);
    hold(ax3, 'on');

    y_min_c = 0.06;
    y_max_c = 380;

    % N=32 失效边界高亮区
    patch(ax3, [21, 44, 44, 21], [y_min_c, y_min_c, y_max_c, y_max_c], ...
        c.bg_warm, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    plot(ax3, N_list, pos_cl(ns.ar.rmse_pair_all), '-.^', 'Color', c.amber, ...
        'MarkerFaceColor', 'w', 'MarkerSize', 4.6, 'LineWidth', sty.lw.secondary);
    plot(ax3, N_list, pos_cl(ns.music.rmse_pair_all), '-s', 'Color', c.violet, ...
        'MarkerFaceColor', c.violet, 'MarkerSize', 4.6, 'LineWidth', sty.lw.main);
    plot(ax3, N_list, pos_cl(ns.rootmusic.rmse_pair_all), '-o', 'Color', c.blue, ...
        'MarkerFaceColor', c.blue, 'MarkerSize', 4.9, 'LineWidth', sty.lw.hero);
    plot(ax3, N_list, pos_cl(ns.esprit.rmse_pair_all), '--d', 'Color', c.green, ...
        'MarkerFaceColor', c.green, 'MarkerSize', 4.6, 'LineWidth', sty.lw.main);
    plot(ax3, N_list, pos_cl(ns.crlb_pair_rmse), '--', 'Color', c.dark, ...
        'LineWidth', 1.8);

    % 清晰标注 N=32 失效边界与 N=128 大样本逼近 CRLB 趋势（零压线、零越界）
    text(ax3, 33.5, 0.25, {'N=32', '失效边界', sprintf('(P_{res}=%.0f%%)', ns.rootmusic.p_res(1))}, ...
        'FontSize', 6.7, 'FontWeight', 'bold', 'Color', c.red, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax3, 129, 25.0, ...
        sprintf('MUSIC: %.1f Hz', ns.music.rmse_pair_all(end)), ...
        'FontSize', 7.1, 'Color', c.violet, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    text(ax3, 129, 1.95, ...
        sprintf('RM/ES: %.2f Hz', min(ns.rootmusic.rmse_pair_all(end), ns.esprit.rmse_pair_all(end))), ...
        'FontSize', 7.2, 'FontWeight', 'bold', 'Color', c.navy, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    text(ax3, 129, 0.26, ...
        sprintf('CRLB: %.2f Hz', ns.crlb_pair_rmse(end)), ...
        'FontSize', 7.1, 'Color', c.dark, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

    set(ax3, 'YScale', 'log');
    xlim(ax3, [21, 136]);
    ylim(ax3, [y_min_c, y_max_c]);
    xticks(ax3, N_list);
    yticks(ax3, [0.1, 1, 10, 100]);
    yticklabels(ax3, {'10^{-1}', '10^{0}', '10^{1}', '10^{2}'});
    xlabel(ax3, '观测数据长度 N (点)');
    ylabel(ax3, '近邻双频 RMSE (Hz)');
    sty.apply_axes_style(ax3, struct('grid', 'y', 'box', 'off'));
    sty.set_panel_title(ax3, '(c)', sprintf('近邻双频 RMSE vs 数据长度 N（SNR=%d dB）', r.snr_fixed_db));

    % 导出 600 DPI PNG 与矢量 PDF（文件名严格对齐 #7）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig6_mc_rmse_crlb', true);
    fprintf('[FIG6] 已导出: %s 与 %s\n', files.png, files.pdf);
end

function x_cross = interp_crossing(x, y, target)
% INTERP_CROSSING 计算单调上升曲线首次跨越 target 的线性插值横坐标
    x_cross = NaN;
    idx = find(y >= target, 1, 'first');
    if isempty(idx)
        return;
    elseif idx == 1
        x_cross = x(1);
        return;
    end
    y1 = y(idx - 1);
    y2 = y(idx);
    if abs(y2 - y1) < 1e-12
        x_cross = x(idx);
    else
        x_cross = x(idx - 1) + (target - y1) / (y2 - y1) * (x(idx) - x(idx - 1));
    end
end
