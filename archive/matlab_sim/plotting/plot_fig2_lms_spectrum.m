function files = plot_fig2_lms_spectrum(cfg)
% PLOT_FIG2_LMS_SPECTRUM 绘制图 2：自适应滤波学习曲线与干扰抑制前后频谱显影对比
% 严格遵循 Nature 科研绘图美学规范与阶段二冻结 Schema，纯 MATLAB 实现。
%
% 输入:
%   cfg   - 可选配置结构体（缺省时自动调用 config_params() 并配置路径）
% 输出:
%   files - 结构体，包含导出文件路径 files.png 与 files.pdf
%           默认输出: matlab_sim/figures/fig2_lms_clutter.{png,pdf}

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

    % 创建 18.5 x 9.0 cm Nature 双栏 1x2 宽幅画幅
    fig = sty.create_figure(18.5, 9.0);
    tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>

    % =========================================================================
    % Panel (a): 自适应滤波学习曲线（100 次 MC 集总平均 + 初期收敛局部放大）
    % =========================================================================
    ax1 = nexttile(1);
    hold(ax1, 'on');

    L  = res.learn;
    ec = res.eigen_check;
    n  = L.n_axis;
    mk_idx = [50, 180, 380, 640, 900];

    h_wien = yline(ax1, L.floor_wiener_db, '--', 'Color', C.dark, 'LineWidth', 1.15);
    h_sn   = yline(ax1, L.floor_sig_noise_db, ':', 'Color', C.gray_dark, 'LineWidth', 1.05);

    h_sd    = plot(ax1, n, L.mse_sd_db,    '-.', 'Color', C.sky,       'LineWidth', 1.25, ...
        'Marker', 'd', 'MarkerIndices', mk_idx, 'MarkerSize', 3.8, 'MarkerFaceColor', 'w');
    h_leaky = plot(ax1, n, L.mse_leaky_db, ':',  'Color', C.violet,    'LineWidth', 1.25, ...
        'Marker', 'v', 'MarkerIndices', mk_idx + 35, 'MarkerSize', 3.8, 'MarkerFaceColor', 'w');
    h_lms   = plot(ax1, n, L.mse_lms_db,   '--', 'Color', C.vermilion, 'LineWidth', 1.25, ...
        'Marker', 's', 'MarkerIndices', mk_idx + 70, 'MarkerSize', 3.8, 'MarkerFaceColor', 'w');
    h_vss   = plot(ax1, n, L.mse_vss_db,   '-',  'Color', C.green,     'LineWidth', 1.35, ...
        'Marker', '^', 'MarkerIndices', mk_idx + 15, 'MarkerSize', 4.0, 'MarkerFaceColor', C.green);
    h_nlms  = plot(ax1, n, L.mse_nlms_db,  '-',  'Color', C.blue,      'LineWidth', 1.60, ...
        'Marker', 'o', 'MarkerIndices', mk_idx, 'MarkerSize', 4.0, 'MarkerFaceColor', C.blue);

    xlim(ax1, [0, 1024]);
    ylim(ax1, [1.5, 31]);
    xticks(ax1, [0, 200, 400, 600, 800, 1024]);
    yticks(ax1, 5:5:30);

    xlabel(ax1, '迭代步数 n');
    ylabel(ax1, '均方误差 10log_{10}E[|e(n)|^2] (dB)');
    sty.apply_axes_style(ax1, struct('grid', 'y'));
    sty.set_panel_title(ax1, '(a)', '自适应滤波学习曲线（100 次集总平均）');

    lgd1 = legend(ax1, [h_nlms, h_vss, h_sd, h_lms, h_leaky, h_wien, h_sn], ...
        {'NLMS (\mu=0.25)', ...
         'VSS-LMS (变步长)', ...
         '最陡下降 SD', ...
         '标准 LMS', ...
         '泄漏 Leaky-LMS', ...
         sprintf('维纳 / MWF(D=4) 下界 (%.2f dB)', L.floor_wiener_db), ...
         sprintf('目标+白噪声底限 (%.2f dB)', L.floor_sig_noise_db)}, ...
        'Location', 'northeast', 'NumColumns', 1);
    sty.style_legend(lgd1, 'FontSize', 7.0);

    % =========================================================================
    % Panel (b): 干扰抑制前后基带频谱显影对比（端到端实中频解调链路）
    % =========================================================================
    ax2 = nexttile(tl, 2);
    hold(ax2, 'on');

    E = res.e2e;
    idx_f = (E.f_hz >= -300) & (E.f_hz <= 300);
    f_sub = E.f_hz(idx_f);

    freqs_uav = cfg.uav.freqs_hz;
    for k = 1:numel(freqs_uav)
        xline(ax2, freqs_uav(k), ':', 'Color', [0.85, 0.60, 0.48], 'LineWidth', 0.85, ...
            'HandleVisibility', 'off');
    end

    h_raw   = plot(ax2, f_sub, E.psd_raw_db(idx_f),  '-',  'Color', C.gray_mid, 'LineWidth', 0.95);
    h_nlms2 = plot(ax2, f_sub, E.psd_nlms_db(idx_f), '--', 'Color', C.green,    'LineWidth', 1.25);
    h_mwf2  = plot(ax2, f_sub, E.psd_mwf_db(idx_f),  '-',  'Color', C.blue,     'LineWidth', 1.55);

    xlim(ax2, [-300, 300]);
    ylim(ax2, [-38, 72]);
    xticks(ax2, -300:100:300);
    yticks(ax2, -30:15:60);

    xlabel(ax2, '频率 (Hz)');
    ylabel(ax2, '功率谱密度 (dB)');
    sty.apply_axes_style(ax2, struct('grid', 'y'));
    sty.set_panel_title(ax2, '(b)', '干扰抑制前后基带频谱显影对比');

    % 精简图例置于右上角完全空白区（f > 50 Hz, y > 49 dB），彻底避开 0 Hz 主峰
    lgd2 = legend(ax2, [h_raw, h_nlms2, h_mwf2], ...
        {sprintf('滤波前 (CSR=%.0f dB)', cfg.clutter.csr_db), ...
         sprintf('NLMS (CRR=%.1f dB)', L.ss_crr_db.nlms), ...
         sprintf('MWF (CRR=%.1f dB)', L.ss_crr_db.mwf)}, ...
        'Location', 'northeast');
    sty.style_legend(lgd2, 'FontSize', 7.1, 'ItemTokenSize', [13, 8]);

    % 零频杂波压低深度指示箭头，文字置于箭头左侧纯空白区（-140..-25 Hz, 34..48 dB）
    pk_raw_dc = max(E.psd_raw_db(idx_f & (abs(E.f_hz) <= 15)));
    pk_mwf_dc = median(E.psd_mwf_db(idx_f & (abs(E.f_hz) <= 15)));
    drop_dc   = pk_raw_dc - pk_mwf_dc;
    plot(ax2, [0, 0], [pk_mwf_dc + 2, pk_raw_dc - 2], '-', ...
        'Color', C.vermilion, 'LineWidth', 1.3, 'HandleVisibility', 'off');
    plot(ax2, 0, pk_mwf_dc + 2, 'v', 'Color', C.vermilion, 'MarkerFaceColor', C.vermilion, ...
        'MarkerSize', 4.3, 'HandleVisibility', 'off');
    text(ax2, -24, 42, {'零频杂波压制', sprintf('> %.0f dB', floor(drop_dc / 5) * 5)}, ...
        'FontName', sty.font_name, 'FontSize', 7.2, 'FontWeight', 'bold', ...
        'Color', C.vermilion, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');

    % 显影的 4 个目标特征峰精简标注（互不重叠，避开图例与主峰）
    pk_40   = max(E.psd_mwf_db(abs(E.f_hz - 40) <= 3));
    pk_180  = max(E.psd_mwf_db(abs(E.f_hz - 180) <= 3));
    pk_m100 = max(E.psd_mwf_db(abs(E.f_hz + 100) <= 3));

    plot(ax2, [40, 62], [pk_40 + 1.5, pk_40 + 8.5], '-', 'Color', C.navy, 'LineWidth', 0.85, ...
        'HandleVisibility', 'off');
    text(ax2, 66, pk_40 + 9.5, {'40 Hz', '(机身)'}, ...
        'FontName', sty.font_name, 'FontSize', 7.1, 'Color', C.navy, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(ax2, 186, pk_180 + 4.5, '180/191 Hz', ...
        'FontName', sty.font_name, 'FontSize', 7.1, 'Color', C.navy, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(ax2, -100, pk_m100 + 4.5, '-100 Hz', ...
        'FontName', sty.font_name, 'FontSize', 7.1, 'Color', C.navy, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    % ---- 全部 tile 布局完成后再在 Panel (a) 空白区创建初期收敛放大内嵌小图 ----
    drawnow;
    pos1 = ax1.Position;
    ax_in = axes(fig, 'Units', ax1.Units, ...
        'Position', [pos1(1) + 0.35 * pos1(3), pos1(2) + 0.25 * pos1(4), ...
                     0.61 * pos1(3), 0.28 * pos1(4)]);
    hold(ax_in, 'on');
    idx_z = 1:150;
    yline(ax_in, L.floor_wiener_db, '--', 'Color', C.dark, 'LineWidth', 0.9);
    plot(ax_in, n(idx_z), L.mse_sd_db(idx_z),    '-.', 'Color', C.sky,       'LineWidth', 1.15);
    plot(ax_in, n(idx_z), L.mse_leaky_db(idx_z), ':',  'Color', C.violet,    'LineWidth', 1.15);
    plot(ax_in, n(idx_z), L.mse_lms_db(idx_z),   '--', 'Color', C.vermilion, 'LineWidth', 1.15);
    plot(ax_in, n(idx_z), L.mse_vss_db(idx_z),   '-',  'Color', C.green,     'LineWidth', 1.25);
    plot(ax_in, n(idx_z), L.mse_nlms_db(idx_z),  '-',  'Color', C.blue,      'LineWidth', 1.50);
    xlim(ax_in, [1, 150]);
    ylim(ax_in, [3, 21]);
    xticks(ax_in, [1, 50, 100, 150]);
    yticks(ax_in, [5, 10, 15, 20]);
    sty.apply_axes_style(ax_in, struct('box', 'on', 'grid', 'y', 'font_size', 6.5, 'line_width', 0.75));
    set(ax_in, 'Color', 'w');
    text(ax_in, 0.97, 0.93, sprintf('前 150 步收敛 (\\lambda_{max}=%.0f, 0发散)', ec.lambda_max), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontName', sty.font_name, 'FontSize', 6.1, 'Color', C.gray_dark);

    % 导出 600 DPI PNG + 矢量 PDF（严格对齐 #7 文件名 fig2_lms_clutter）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig2_lms_clutter', true);
    fprintf('[FIG2] 已导出: %s | %s\n', files.png, files.pdf);
end
