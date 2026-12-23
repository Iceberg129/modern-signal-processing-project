function files = plot_fig3_mwf_smallsample(cfg)
% PLOT_FIG3_MWF_SMALLSAMPLE 绘制图 3：小样本降秩 MWF 优势与双通道/单通道 LP 目标保幅对比
% 严格遵循 Nature 科研绘图美学规范与阶段二冻结 Schema，纯 MATLAB 实现。
% 布局：上2下1（18.5 x 12.8 cm），兼顾曲线细节、对称双栏图例与底部宽幅分组柱状图高可读性。
%
% 输入:
%   cfg   - 可选配置结构体（缺省时自动调用 config_params() 并配置路径）
% 输出:
%   files - 结构体，包含导出文件路径 files.png 与 files.pdf
%           默认输出: matlab_sim/figures/fig3_mwf_smallsample.{png,pdf}

    plot_dir = fileparts(mfilename('fullpath'));
    root_dir = fileparts(plot_dir);
    exp_dir  = fullfile(root_dir, 'experiments');
    src_dir  = fullfile(root_dir, 'src');
    if isempty(strfind(path, root_dir)), addpath(root_dir); end %#ok<STREMP>
    if isempty(strfind(path, plot_dir)), addpath(plot_dir); end %#ok<STREMP>
    if isempty(strfind(path, exp_dir)),  addpath(exp_dir);  end %#ok<STREMP>
    if isempty(strfind(path, src_dir)),  addpath(src_dir);  end %#ok<STREMP>

    if nargin < 1 || isempty(cfg)
        cfg = config_params();
    end

    mat_path = fullfile(cfg.paths.results, 'exp2_clutter_suppression.mat');
    if exist(mat_path, 'file')
        S = load(mat_path, 'res');
        res = S.res;
    else
        res = exp2_clutter_suppression(cfg);
    end

    sty = plot_style();
    C   = sty.colors;
    ss  = res.small_sample;
    ap  = res.amp_preserve;

    % 创建 18.5 x 12.8 cm 上2下1 Nature 复合画幅
    fig = sty.create_figure(18.5, 12.8);
    tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>

    % =========================================================================
    % Panel (a): 独立测试集输出 SINR vs MWF 分解级数 D (M=16, N_test=2000)
    % =========================================================================
    ax1 = nexttile(1);
    hold(ax1, 'on');

    % 高亮 D = 2..4 降秩最优区（覆盖数据区间 [-29, 11.8]，不与顶部图例区冲突）
    patch(ax1, [1.7, 4.3, 4.3, 1.7], [-29, -29, 11.8, 11.8], C.bg_blue, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');

    % Oracle 维纳理论参考线
    h_ora1 = yline(ax1, ss.sinr_oracle_db, '--', 'Color', C.dark, 'LineWidth', 1.15);

    % 选取 N = [20, 28, 40, 128] 四条代表性曲线（对应索引 1, 2, 3, 5）
    idx_show   = [1, 2, 3, 5];
    col_list   = {C.vermilion, C.amber, C.green, C.blue};
    ls_list    = {'--', '-.', '-', '-'};
    mk_list    = {'s', '^', 'd', 'o'};
    h_curves   = gobjects(1, numel(idx_show));
    lbl_curves = cell(1, numel(idx_show));

    D_list = ss.D_list;
    for k = 1:numel(idx_show)
        iN = idx_show(k);
        y_d = ss.sinr_mwf_db(iN, :);
        lw_k = sty.lw.secondary;
        if k == 4, lw_k = sty.lw.hero; end
        if k <= 2, lw_k = 1.45; end
        h_curves(k) = plot(ax1, D_list, y_d, 'LineStyle', ls_list{k}, ...
            'Color', col_list{k}, 'LineWidth', lw_k, ...
            'Marker', mk_list{k}, 'MarkerSize', 4.1, ...
            'MarkerFaceColor', col_list{k}, 'MarkerIndices', [1, 2, 3, 4, 6, 8, 12, 16]);
        if ss.is_rank_deficient(iN)
            lbl_curves{k} = sprintf('N=%d (L=%d, 秩亏)', ss.N_list(iN), ss.L_list(iN));
        else
            lbl_curves{k} = sprintf('N=%d (L=%d)', ss.N_list(iN), ss.L_list(iN));
        end
    end

    % 在右侧 D=16 处用空心五角星对比标出秩亏 N=20/28 全秩维纳 (SMI) 退化点
    h_smi_pt = plot(ax1, [16, 16], [ss.sinr_wiener_db(1), ss.sinr_wiener_db(2)], 'p', ...
        'Color', C.red, 'MarkerFaceColor', 'w', 'MarkerSize', 7.0, 'LineWidth', 1.2);
    text(ax1, 15.2, ss.sinr_wiener_db(2) - 0.2, sprintf('SMI(N=28): %.1f dB', ss.sinr_wiener_db(2)), ...
        'FontName', sty.font_name, 'FontSize', 7.0, 'Color', C.red, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    text(ax1, 15.2, ss.sinr_wiener_db(1) + 0.1, sprintf('SMI(N=20): %.1f dB', ss.sinr_wiener_db(1)), ...
        'FontName', sty.font_name, 'FontSize', 7.0, 'Color', C.red, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');

    % 使用 cell 数组多行标注（无 TeX 转义告警），置于左下蓝带纯空白区
    text(ax1, 3.0, -27.5, {'降秩最优区', 'D = 2–4'}, ...
        'FontName', sty.font_name, 'FontSize', 7.2, 'FontWeight', 'bold', ...
        'Color', C.navy, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    xlim(ax1, [1, 16.7]);
    ylim(ax1, [-29, 29.5]);
    xticks(ax1, [1, 2, 4, 6, 8, 10, 12, 14, 16]);
    yticks(ax1, -25:10:15);

    xlabel(ax1, 'MWF 分解级数 D（总抽头数 M = 16）');
    ylabel(ax1, '独立测试集输出 SINR (dB)');
    sty.apply_axes_style(ax1, struct('grid', 'y'));
    sty.set_panel_title(ax1, '(a)', 'MWF 降阶性能随分解级数 D 变化');

    % 顶部 2 列图例置于 Oracle 上方纯空白区（y=14..29.5），零数据遮挡
    lgd1 = legend(ax1, [h_curves, h_ora1, h_smi_pt], ...
        [lbl_curves, {sprintf('Oracle 维纳 (%.1f dB)', ss.sinr_oracle_db), '全秩 SMI (N=20/28)'}], ...
        'Location', 'north', 'NumColumns', 2);
    sty.style_legend(lgd1, 'FontSize', 6.7);

    % =========================================================================
    % Panel (b): 独立测试集输出 SINR vs 训练样本长度 N (M=16)
    % =========================================================================
    ax2 = nexttile(2);
    hold(ax2, 'on');

    x_idx = 1:numel(ss.N_list);
    % 淡暖色区域标注 L < M 秩亏工况 (N = 20, 28)，高度与 Panel (a) 蓝带严格齐平
    patch(ax2, [0.65, 2.42, 2.42, 0.65], [-29, -29, 11.8, 11.8], C.bg_warm, ...
        'EdgeColor', 'none', 'HandleVisibility', 'off');

    h_ora2  = yline(ax2, ss.sinr_oracle_db, '--', 'Color', C.dark, 'LineWidth', 1.15);
    h_mwf_b = plot(ax2, x_idx, ss.best_sinr_mwf_db, '-', 'Color', C.blue, ...
        'LineWidth', sty.lw.hero, 'Marker', 'o', 'MarkerSize', 5.0, 'MarkerFaceColor', C.blue);
    h_mwf3  = plot(ax2, x_idx, ss.sinr_mwf_db(:, 3), '-.', 'Color', C.sky, ...
        'LineWidth', 1.35, 'Marker', 'd', 'MarkerSize', 4.3, 'MarkerFaceColor', 'w');
    h_wien2 = plot(ax2, x_idx, ss.sinr_wiener_db, '--', 'Color', C.vermilion, ...
        'LineWidth', 1.50, 'Marker', 's', 'MarkerSize', 4.8, 'MarkerFaceColor', C.vermilion);
    h_lp6   = plot(ax2, x_idx, ss.sinr_lp_db, ':', 'Color', C.violet, ...
        'LineWidth', 1.45, 'Marker', '^', 'MarkerSize', 4.6, 'MarkerFaceColor', 'w');

    % 突出标注秩亏区 MWF 相对全秩维纳的显著增益（竖线+粗体增益值，完全避开曲线与图例）
    y_txt_pos = [-18.2, -19.2];
    x_txt_off = [0.16, 0.19];
    for i_g = 1:2
        y_lo = ss.sinr_wiener_db(i_g);
        y_hi = ss.best_sinr_mwf_db(i_g);
        plot(ax2, [i_g + 0.11, i_g + 0.11], [y_lo + 0.7, y_hi - 0.7], '-', ...
            'Color', C.navy, 'LineWidth', 1.05, 'HandleVisibility', 'off');
        text(ax2, i_g + x_txt_off(i_g), y_txt_pos(i_g), ...
            sprintf('+%.1f dB', ss.mwf_gain_over_wiener_db(i_g)), ...
            'FontName', sty.font_name, 'FontSize', 7.1, 'FontWeight', 'bold', ...
            'Color', C.navy, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end

    % 秩亏区标签置于 Oracle 虚线下方纯空白暖带中（y = 8.5 dB）
    text(ax2, 1.53, 8.8, {'L < M 秩亏区', '(免求逆优势)'}, ...
        'FontName', sty.font_name, 'FontSize', 7.2, 'FontWeight', 'bold', ...
        'Color', C.red, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

    xlim(ax2, [0.65, 5.35]);
    ylim(ax2, [-29, 29.5]); % 与 Panel (a) 共享一致 Y 轴刻度，符合 Nature 行对齐规范
    xticks(ax2, x_idx);
    xt_labels = cell(1, numel(ss.N_list));
    for k = 1:numel(ss.N_list)
        xt_labels{k} = sprintf('%d\\newline(L=%d)', ss.N_list(k), ss.L_list(k));
    end
    xticklabels(ax2, xt_labels);
    yticks(ax2, -25:10:15);

    xlabel(ax2, '训练样本长度 N（有效快拍 L = N - M + 1）');
    ylabel(ax2, '独立测试集输出 SINR (dB)');
    sty.apply_axes_style(ax2, struct('grid', 'y'));
    sty.set_panel_title(ax2, '(b)', '小样本独立测试集 SINR 对比（M = 16）');

    % 与 Panel (a) 镜像对齐的顶部 2 列图例（Oracle 上方纯空白区），零数据遮挡
    lgd2 = legend(ax2, [h_mwf_b, h_mwf3, h_wien2, h_lp6, h_ora2], ...
        {'MWF (最优 D=2–4)', 'MWF (固定 D=3)', '全秩维纳 SMI', ...
         '单通道 LP (p=6)', sprintf('Oracle (%.1f dB)', ss.sinr_oracle_db)}, ...
        'Location', 'north', 'NumColumns', 2);
    sty.style_legend(lgd2, 'FontSize', 6.7);

    % =========================================================================
    % Panel (c): 底部跨两列宽幅分组柱状图 — 目标 4 频点保幅传递增益对比
    % =========================================================================
    ax3 = nexttile(3, [1, 2]);
    hold(ax3, 'on');

    g_mwf = ap.gain_mwf(:);
    if isfield(ap, 'gain_nlms_frozen')
        g_nlms   = ap.gain_nlms_frozen(:);
        nlms_lbl = 'NLMS (稳态权)';
    else
        g_nlms   = ap.gain_nlms(:);
        nlms_lbl = '双通道 NLMS';
    end
    g_lp3 = ap.gain_lp3_analytic(:);
    g_lp6 = ap.gain_lp_analytic(:);

    Y_bar = [g_mwf, g_nlms, g_lp3, g_lp6]; % 4 x 4
    b = bar(ax3, 1:4, Y_bar, 'grouped', 'BarWidth', 0.86);

    bar_cols = {C.blue, C.green, C.amber, C.vermilion};
    for m = 1:numel(b)
        b(m).FaceColor = bar_cols{m};
        b(m).EdgeColor = C.dark;
        b(m).LineWidth = 0.70;
    end

    % 水平 1.0 理想无失真保幅参考线
    h_ref1 = yline(ax3, 1.0, '--', 'Color', C.dark, 'LineWidth', 1.15);

    % 柱顶数值与 dB 衰减紧致标注（微调相邻 LP 柱微偏，彻底零水平触碰）
    dist_lp3 = ap.distort_lp3_db(:);
    dist_lp6 = ap.distort_lp_db(:);
    for m = 1:numel(b)
        x_end = b(m).XEndPoints;
        y_end = b(m).YEndPoints;
        for j = 1:numel(x_end)
            x_off = 0;
            if m <= 2
                lbl_v   = sprintf('%.2f', y_end(j));
                txt_col = C.dark;
                y_off   = 0.025;
            elseif m == 3
                lbl_v   = {sprintf('%.2f', y_end(j)), sprintf('(%.0fdB)', dist_lp3(j))};
                txt_col = [0.56, 0.35, 0.00];
                y_off   = 0.022;
                if j == 1, x_off = 0.004; end
            else
                lbl_v   = {sprintf('%.2f', y_end(j)), sprintf('(%.0fdB)', dist_lp6(j))};
                txt_col = C.vermilion;
                y_off   = 0.022;
                if j == 1, x_off = 0.040; end
            end
            text(ax3, x_end(j) + x_off, y_end(j) + y_off, lbl_v, ...
                'FontName', sty.font_name, 'FontSize', 6.1, 'Color', txt_col, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
    end

    xlim(ax3, [0.45, 4.55]);
    ylim(ax3, [0, 1.34]);
    xticks(ax3, 1:4);
    xticklabels(ax3, { ...
        '40 Hz (机身低速多普勒)', ...
        '180 Hz (旋翼近邻边带 1)', ...
        '191 Hz (旋翼近邻边带 2)', ...
        '-100 Hz (负频镜像边带)'});
    yticks(ax3, 0:0.25:1.00);

    xlabel(ax3, '无人机回波特征频率分量');
    ylabel(ax3, '幅度传递增益 |A_{est,k}| / A_k');
    sty.apply_axes_style(ax3, struct('grid', 'y'));
    sty.set_panel_title(ax3, '(c)', '目标保幅定量对比（双通道无失真 vs 单通道 LP 陷波衰减）');

    % 单行精简居中图例，左右留有充足边距不碰坐标轴
    lgd3 = legend(ax3, [b(1), b(2), b(3), b(4), h_ref1], ...
        {'MWF (D=4)', nlms_lbl, '单通道 LP (p=3)', '单通道 LP (p=6)', '理想无失真 (=1.0)'}, ...
        'Location', 'north', 'NumColumns', 5);
    sty.style_legend(lgd3, 'FontSize', 7.3, 'ItemTokenSize', [13, 8]);

    % 导出 600 DPI PNG + 矢量 PDF（严格对齐 #7 文件名 fig3_mwf_smallsample）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig3_mwf_smallsample', true);
    fprintf('[FIG3] 已导出: %s | %s\n', files.png, files.pdf);
end
