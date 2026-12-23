function files = plot_fig1_ddc(cfg)
% PLOT_FIG1_DDC 绘制图 1：模拟回波时域波形、基带功率谱、STFT 时频图与载波失配影响
% 严格遵循 Nature 科研绘图美学规范与阶段二冻结 Schema，纯 MATLAB 实现。
%
% 输入:
%   cfg   - 可选配置结构体（缺省时自动调用 config_params() 并配置路径）
% 输出:
%   files - 结构体，包含导出文件路径 files.png 与 files.pdf
%           默认输出: matlab_sim/figures/fig1_echo_ddc.{png,pdf}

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

    mat_path = fullfile(cfg.paths.results, 'exp1_echo_ddc.mat');
    if exist(mat_path, 'file')
        S = load(mat_path, 'res');
        res = S.res;
    else
        res = exp1_echo_ddc(cfg);
    end

    sty = plot_style();
    C   = sty.colors;

    % 创建 18.5 x 13.0 cm Nature 双栏四子图画幅
    fig = sty.create_figure(18.5, 13.0);
    tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>

    % =========================================================================
    % Panel (a): 时域波形对比（0-20 ms 实中频 vs 基带复包络实部 vs 纯目标回波）
    % =========================================================================
    ax1 = nexttile(1);
    hold(ax1, 'on');

    t_if_ms = res.t_if_zoom * 1e3;
    idx_if  = t_if_ms <= 20.0 + 1e-9;
    t_bb_ms = res.t_bb * 1e3;
    idx_bb  = t_bb_ms <= 20.0 + 1e-9;

    % 先画高频实中频信号作为柔和背景，再叠画基带包络与微弱纯目标
    h_if  = plot(ax1, t_if_ms(idx_if), res.x_if_zoom(idx_if), '-', ...
        'Color', [0.72, 0.84, 0.93], 'LineWidth', 0.95);
    h_bb  = plot(ax1, t_bb_ms(idx_bb), real(res.u_bb_main(idx_bb)), '-', ...
        'Color', C.blue, 'LineWidth', sty.lw.main);
    h_sig = plot(ax1, t_bb_ms(idx_bb), real(res.s_bb_true(idx_bb)), '-', ...
        'Color', C.vermilion, 'LineWidth', 1.60);

    xlim(ax1, [0, 20]);
    ylim(ax1, [-54, 72]);
    xticks(ax1, 0:5:20);
    yticks(ax1, -40:20:60);

    xlabel(ax1, '时间 (ms)');
    ylabel(ax1, '信号幅值');
    sty.apply_axes_style(ax1, struct('grid', 'y'));
    sty.set_panel_title(ax1, '(a)', '时域波形对比（强杂波淹没微弱目标）');

    lgd1 = legend(ax1, [h_if, h_bb, h_sig], ...
        {'实中频 x_{IF}(t)', 'DDC 基带 Re[u_{BB}(t)]', '纯目标 Re[s(t)]'}, ...
        'Location', 'northwest', 'NumColumns', 2);
    sty.style_legend(lgd1, 'FontSize', 7.4);

    % 精简量化角标置于右下角绝对空白区（右侧曲线均高于 -30）
    text(ax1, 19.6, -49.5, sprintf('CSR = %.1f dB | DDC 相对误差 = %.2f%%', ...
        res.metrics.csr_bb_meas_db, res.metrics.ddc_rel_err * 100), ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'FontName', sty.font_name, 'FontSize', 7.3, 'Color', C.gray_dark);

    % =========================================================================
    % Panel (b): 基带功率谱与第 2 章 AR(3) 理论杂波谱
    % =========================================================================
    ax2 = nexttile(2);
    hold(ax2, 'on');

    freqs_uav = cfg.uav.freqs_hz;
    for k = 1:numel(freqs_uav)
        xline(ax2, freqs_uav(k), ':', 'Color', [0.86, 0.62, 0.50], 'LineWidth', 0.85, ...
            'HandleVisibility', 'off');
    end

    h_psd_bb  = plot(ax2, res.f_psd, res.psd_bb_ideal_db, '-', ...
        'Color', C.blue, 'LineWidth', 1.15);
    h_psd_th  = plot(ax2, res.f_psd, res.psd_clutter_th_db, '--', ...
        'Color', C.dark, 'LineWidth', 1.35);
    h_psd_sig = plot(ax2, res.f_psd, res.psd_sig_ideal_db, '-', ...
        'Color', C.vermilion, 'LineWidth', 1.05);

    xlim(ax2, [-500, 500]);
    ylim(ax2, [-42, 72]);
    xticks(ax2, -500:250:500);
    yticks(ax2, -40:20:60);

    xlabel(ax2, '频率 (Hz)');
    ylabel(ax2, '功率谱密度 (dB)');
    sty.apply_axes_style(ax2, struct('grid', 'y'));
    sty.set_panel_title(ax2, '(b)', '基带功率谱与 AR(3) 理论杂波谱');

    % 图例置于完全空白的左上角区域（-500..-140 Hz, 40..72 dB），零遮挡
    lgd2 = legend(ax2, [h_psd_bb, h_psd_th, h_psd_sig], ...
        {'解调基带实测谱', 'AR(3)+信道理论谱', '纯目标参考谱'}, ...
        'Location', 'northwest');
    sty.style_legend(lgd2, 'FontSize', 7.3);

    % 清晰频点文字标注与指示短线，互不遮挡
    plot(ax2, [40, 82], [29, 45], '-', 'Color', C.vermilion, 'LineWidth', 0.85, ...
        'HandleVisibility', 'off');
    text(ax2, 88, 46, '40 Hz 机身被淹没', ...
        'FontName', sty.font_name, 'FontSize', 7.3, 'Color', C.vermilion, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(ax2, 206, 29, '180/191 Hz', ...
        'FontName', sty.font_name, 'FontSize', 7.3, 'Color', C.vermilion, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(ax2, -116, 21, '-100 Hz', ...
        'FontName', sty.font_name, 'FontSize', 7.3, 'Color', C.vermilion, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');

    % =========================================================================
    % Panel (c): 基带 STFT 时频图（纯手写海明窗 STFT + Viridis 科学色图）
    % =========================================================================
    ax3 = nexttile(3);
    imagesc(ax3, res.stft_t, res.stft_f, res.stft_mag_db);
    axis(ax3, 'xy');
    colormap(ax3, sty.cmap_viridis(256));
    clim(ax3, [-18, 44]);

    xlim(ax3, [0, res.N_long / res.fs]);
    ylim(ax3, [-300, 300]);
    xticks(ax3, 0:0.2:1.0);
    yticks(ax3, -300:150:300);

    xlabel(ax3, '时间 (s)');
    ylabel(ax3, '频率 (Hz)');
    sty.apply_axes_style(ax3, struct('box', 'on', 'grid', 'off', 'tick_dir', 'out'));
    sty.set_panel_title(ax3, '(c)', '基带短时傅里叶时频图（STFT）');

    cb = colorbar(ax3);
    cb.Label.String = '功率强度 (dB)';
    cb.Label.FontName = sty.font_name;
    cb.Label.FontSize = sty.fs.label - 0.5;
    cb.FontName = sty.font_name;
    cb.FontSize = sty.fs.small;
    cb.Box = 'off';
    cb.TickDirection = 'out';

    % 高对比浅色标注（置于深色底区域，文字清晰锐利）
    text(ax3, 0.03, 66, '强零频地物杂波带', ...
        'FontName', sty.font_name, 'FontSize', 7.5, 'FontWeight', 'bold', ...
        'Color', [1, 1, 1], 'HorizontalAlignment', 'left');
    text(ax3, 0.03, 234, '弱旋翼边带 (180/191 Hz)', ...
        'FontName', sty.font_name, 'FontSize', 7.3, ...
        'Color', [0.96, 0.96, 0.96], 'HorizontalAlignment', 'left');
    text(ax3, 0.03, -142, '弱负频边带 (-100 Hz)', ...
        'FontName', sty.font_name, 'FontSize', 7.3, ...
        'Color', [0.96, 0.96, 0.96], 'HorizontalAlignment', 'left');

    % =========================================================================
    % Panel (d): 载波频偏/相偏影响（局部频谱平移 + 右上空旷区嵌入式相位差小图）
    % =========================================================================
    ax4 = nexttile(4);
    hold(ax4, 'on');

    idx_zoom = (res.f_psd >= 145) & (res.f_psd <= 258);
    f_z      = res.f_psd(idx_zoom);
    p_id_z   = res.psd_bb_ideal_db(idx_zoom);
    p_cfo_z  = res.psd_bb_cfo_db(idx_zoom);

    h_id  = plot(ax4, f_z, p_id_z,  '-',  'Color', C.blue,      'LineWidth', sty.lw.main);
    h_cfo = plot(ax4, f_z, p_cfo_z, '--', 'Color', C.vermilion, 'LineWidth', sty.lw.main);

    % 精确定位 191 Hz 峰顶用于画水平 -12 Hz 平移箭头
    sub_191 = (f_z >= 187) & (f_z <= 195);
    f_191_s = f_z(sub_191);
    p_191_s = p_id_z(sub_191);
    [y_191, idx_pk] = max(p_191_s);
    f_191 = f_191_s(idx_pk);

    xlim(ax4, [145, 258]);
    ylim(ax4, [-32, 62]);
    xticks(ax4, 150:25:250);
    yticks(ax4, -30:15:45);

    % 平移指示箭头（位于 29.5 dB，远低于顶部图例，零碰撞）
    y_arr = y_191 + 2.8;
    plot(ax4, [f_191, f_191 - res.cfo_hz], [y_arr, y_arr], '-', ...
        'Color', C.dark, 'LineWidth', 1.15, 'HandleVisibility', 'off');
    plot(ax4, f_191 - res.cfo_hz, y_arr, '<', 'Color', C.dark, ...
        'MarkerFaceColor', C.dark, 'MarkerSize', 4.3, 'HandleVisibility', 'off');
    text(ax4, f_191 - 0.5 * res.cfo_hz, y_arr + 1.8, ...
        sprintf('\\Deltaf = %.1f Hz', res.metrics.meas_freq_shift_hz), ...
        'FontName', sty.font_name, 'FontSize', 7.2, 'FontWeight', 'bold', ...
        'Color', C.dark, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    xlabel(ax4, '频率 (Hz)');
    ylabel(ax4, '功率谱密度 (dB)');
    sty.apply_axes_style(ax4, struct('grid', 'y'));
    sty.set_panel_title(ax4, '(d)', '载波频偏与相偏影响（局部谱与相位差）');

    % 图例置于顶部宽裕留白区（y > 46 dB），彻底高于谱峰、箭头与右侧小图
    lgd4 = legend(ax4, [h_id, h_cfo], ...
        {'理想 (\Deltaf=0, \Delta\phi_0=0)', ...
         sprintf('失配 (\\Deltaf=%d Hz, \\Delta\\phi_0=%.1f)', res.cfo_hz, res.cpo_rad)}, ...
        'Location', 'northwest');
    sty.style_legend(lgd4, 'FontSize', 7.1, 'ItemTokenSize', [13, 8]);

    % ---- 内嵌解卷绕相位差小图（置于右中空白区 f=218..256 Hz, y=+8..+38 dB，零碰撞） ----
    drawnow;
    pos4 = ax4.Position;
    ax_in = axes(fig, 'Units', ax4.Units, ...
        'Position', [pos4(1) + 0.65 * pos4(3), pos4(2) + 0.43 * pos4(4), ...
                     0.32 * pos4(3), 0.32 * pos4(4)]);
    hold(ax_in, 'on');
    plot(ax_in, res.phase_diff_n, res.phase_diff_meas, '-', ...
        'Color', C.blue, 'LineWidth', 1.30);
    idx_m = 1:33:numel(res.phase_diff_n);
    plot(ax_in, res.phase_diff_n(idx_m), res.phase_diff_theory(idx_m), 'o', ...
        'Color', C.vermilion, 'MarkerFaceColor', 'w', 'MarkerSize', 3.0, 'LineWidth', 0.85);
    xlim(ax_in, [0, 200]);
    ylim(ax_in, [-17.5, 1.5]);
    xticks(ax_in, [0, 100, 200]);
    yticks(ax_in, [-15, -8, 0]);
    xlabel(ax_in, '样本 n', 'FontSize', 6.5);
    ylabel(ax_in, '\Delta\phi (rad)', 'FontSize', 6.5);
    sty.apply_axes_style(ax_in, struct('box', 'on', 'grid', 'off', 'font_size', 6.2, 'line_width', 0.75));
    set(ax_in, 'Color', 'w');
    text(ax_in, 0.95, 0.92, {'实测(线)', '理论(圈)'}, ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'FontName', sty.font_name, 'FontSize', 6.0, 'Color', C.gray_dark);

    % 导出 600 DPI PNG + 矢量 PDF（严格对齐 #7 文件名 fig1_echo_ddc）
    files = sty.save_pub_figure(fig, cfg.paths.figures, 'fig1_echo_ddc', true);
    fprintf('[FIG1] 已导出: %s | %s\n', files.png, files.pdf);
end
