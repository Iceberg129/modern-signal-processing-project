function varargout = plot_style(action, varargin)
% PLOT_STYLE 全项目统一 Nature 科研绘图美学规范与导出工具库（纯 MATLAB 实现）
% 兼顾 Nature 期刊视觉准则（极简双轴、色盲友好高对比色板、清晰字号层级、无框图例、
% 规整面板标号与矢量化导出）及 Windows MATLAB R2024a 中英混排清晰度（无中文乱码）。
%
% 用法 1（推荐，结构体 + 函数句柄）:
%   sty = plot_style();
%   fig = sty.create_figure(18, 12.5);
%   sty.apply_axes_style(ax);                        % 可选第2参 opts struct
%   sty.set_panel_title(ax, '(a)', '时域波形对比');   % 左对齐粗体面板标号 + 标题
%   sty.add_panel_label(ax, '(a)');                  % 独立面板角标（可选 dx, dy）
%   sty.style_legend(lgd);                           % 无框紧凑科研图例
%   files = sty.save_pub_figure(fig, out_dir, base_name); % 导出 600 DPI PNG + 矢量 PDF
%
% 用法 2（直接按操作名调用）:
%   fig   = plot_style('create_figure', width_cm, height_cm);
%   ax    = plot_style('apply_axes_style', ax, opts);
%   t     = plot_style('set_panel_title', ax, label, title_str);
%   h     = plot_style('add_panel_label', ax, label, dx, dy);
%   lgd   = plot_style('style_legend', lgd, varargin{:});
%   files = plot_style('save_pub_figure', fig, out_dir, base_name, close_fig);
%   cmap  = plot_style('cmap_viridis', n);
%   cmap  = plot_style('cmap_inferno', n);

    if nargin == 0 || isempty(action)
        varargout{1} = build_style_struct();
        return;
    end

    switch lower(char(action))
        case 'get'
            varargout{1} = build_style_struct();
        case 'create_figure'
            varargout{1} = create_figure_impl(varargin{:});
        case 'apply_axes_style'
            varargout{1} = apply_axes_style_impl(varargin{:});
        case 'set_panel_title'
            varargout{1} = set_panel_title_impl(varargin{:});
        case 'add_panel_label'
            varargout{1} = add_panel_label_impl(varargin{:});
        case 'style_legend'
            varargout{1} = style_legend_impl(varargin{:});
        case 'save_pub_figure'
            varargout{1} = save_pub_figure_impl(varargin{:});
        case 'cmap_viridis'
            varargout{1} = cmap_viridis_impl(varargin{:});
        case 'cmap_inferno'
            varargout{1} = cmap_inferno_impl(varargin{:});
        otherwise
            error('plot_style:UnknownAction', '未知操作: %s', char(action));
    end
end

% =========================================================================
% 核心样式配置构建
% =========================================================================
function sty = build_style_struct()
    % 1. 字体选择：在 Windows MATLAB R2024a 下优先 Microsoft YaHei（PNG 与矢量 PDF 均无乱码且支持真粗体）
    sty.font_name   = select_cjk_font();
    sty.font_en     = 'Arial';
    sty.interpreter = 'tex';

    % 2. 字号层级（面向 18 cm 期刊双栏幅宽，确保所有含上下标渲染字形均 >= 5 pt）
    sty.fs.tick   = 8.5;
    sty.fs.label  = 9.5;
    sty.fs.title  = 10.0;
    sty.fs.panel  = 10.5;
    sty.fs.legend = 8.0;
    sty.fs.annot  = 8.0;
    sty.fs.small  = 7.5;

    % 3. 线宽与标记尺寸层级（突出核心方法，弱化参考底线）
    sty.lw.hero      = 1.85;
    sty.lw.main      = 1.50;
    sty.lw.secondary = 1.25;
    sty.lw.ref       = 1.10;
    sty.lw.thin      = 0.85;
    sty.lw.axes      = 0.90;

    sty.ms.main  = 5.2;
    sty.ms.small = 4.0;
    sty.ms.large = 6.5;

    % 4. Okabe-Ito + NPG 融合科研配色（色盲友好、灰度打印可辨、白底高对比、低刺眼度）
    c.blue        = [0.000, 0.447, 0.698]; % #0072B2 主方法/核心曲线 (MWF/APES/Root-MUSIC)
    c.navy        = [0.059, 0.302, 0.573]; % #0F4D92 深蓝主强调
    c.vermilion   = [0.835, 0.369, 0.000]; % #D55E00 强对比/失配/对照组 (CFO/LP/MVDR/AIC)
    c.red         = [0.714, 0.263, 0.259]; % #B64342 告警/基线退化/错估
    c.green       = [0.000, 0.620, 0.451]; % #009E73 改进变体/正向收益 (NLMS/ESPRIT/MDL)
    c.teal        = [0.165, 0.616, 0.561]; % #2A9D8F 青绿辅助
    c.violet      = [0.478, 0.318, 0.584]; % #7A5195 紫罗兰 (MUSIC/Leaky-LMS，白底高对比)
    c.magenta     = [0.800, 0.475, 0.655]; % #CC79A7 柔紫 (Okabe-Ito)
    c.amber       = [0.902, 0.624, 0.000]; % #E69F00 琥珀黄 (VSS-LMS/AR)
    c.sky         = [0.337, 0.706, 0.914]; % #56B4E9 天蓝 (次级曲线/SD)
    c.dark        = [0.153, 0.153, 0.153]; % #272727 炭黑（坐标轴、理论参考线、CRLB）
    c.gray_dark   = [0.320, 0.320, 0.320]; % #525252 深灰（次级参考）
    c.gray_mid    = [0.540, 0.540, 0.540]; % #8A8A8A 中灰（原始未滤波背景）
    c.gray_light  = [0.780, 0.780, 0.780]; % #C7C7C7 浅灰（弱参考/原始噪声底）
    c.bg_blue     = [0.918, 0.953, 0.980]; % #EAF3FA 淡蓝高亮区（最优降阶区）
    c.bg_warm     = [0.992, 0.937, 0.914]; % #FDEFE9 淡暖高亮区（秩亏/失效区）
    c.bg_green    = [0.918, 0.969, 0.945]; % #EAF7F1 淡绿高亮区（达标区）

    % 默认 7 色序（强制搭配线型/标记，满足灰度可辨）
    c.order = [ ...
        c.blue; ...
        c.vermilion; ...
        c.green; ...
        c.violet; ...
        c.amber; ...
        c.sky; ...
        c.dark];

    sty.colors     = c;
    sty.linestyles = {'-', '--', '-.', ':', '-', '--', '-.'};
    sty.markers    = {'o', 's', '^', 'd', 'v', 'p', 'h'};

    % 5. 导出函数句柄（供 plot_fig1 ~ plot_fig6 直接调用）
    sty.create_figure    = @create_figure_impl;
    sty.apply_axes_style = @apply_axes_style_impl;
    sty.set_panel_title  = @set_panel_title_impl;
    sty.add_panel_label  = @add_panel_label_impl;
    sty.style_legend     = @style_legend_impl;
    sty.save_pub_figure  = @save_pub_figure_impl;
    sty.cmap_viridis     = @cmap_viridis_impl;
    sty.cmap_inferno     = @cmap_inferno_impl;
end

function font_name = select_cjk_font()
    persistent cached_font
    if ~isempty(cached_font)
        font_name = cached_font;
        return;
    end
    if ispc
        % Windows MATLAB R2024a 下 'Microsoft YaHei' 直接映射 msyh.ttc，
        % 在 PNG 与矢量 PDF 中均清晰无方块且支持正常粗体；非 Windows 环境回退。
        font_name = 'Microsoft YaHei';
        try
            avail = listfonts;
            if ~any(strcmpi(avail, 'Microsoft YaHei'))
                % 在中文 Windows 中 listfonts 常列出 'Microsoft YaHei UI' 与本地化名，
                % 实测 'Microsoft YaHei' 仍可直接生效，仅当完全无 YaHei 时回退 SimHei/Arial
                if ~any(contains(avail, 'YaHei', 'IgnoreCase', true))
                    if any(strcmpi(avail, 'SimHei'))
                        font_name = 'SimHei';
                    else
                        font_name = 'Arial';
                    end
                end
            end
        catch
            font_name = 'Microsoft YaHei';
        end
    else
        font_name = 'Arial';
    end
    cached_font = font_name;
end

% =========================================================================
% 1. 创建隐藏窗口并设定全局默认字体与物理厘米画幅
% =========================================================================
function fig = create_figure_impl(width_cm, height_cm)
    if nargin < 1 || isempty(width_cm),  width_cm  = 18.0; end
    if nargin < 2 || isempty(height_cm), height_cm = 12.0; end

    sty = build_style_struct();
    fig = figure( ...
        'Visible', 'off', ...
        'Color', 'w', ...
        'Units', 'centimeters', ...
        'Position', [2, 2, width_cm, height_cm], ...
        'PaperUnits', 'centimeters', ...
        'PaperSize', [width_cm, height_cm], ...
        'PaperPosition', [0, 0, width_cm, height_cm], ...
        'InvertHardcopy', 'off', ...
        'Renderer', 'painters');

    % 统一图内所有对象默认字体与 TeX 解析器（绝不对中文启用 latex 解析器）
    set(fig, ...
        'DefaultAxesFontName', sty.font_name, ...
        'DefaultTextFontName', sty.font_name, ...
        'DefaultLegendFontName', sty.font_name, ...
        'DefaultColorbarFontName', sty.font_name, ...
        'DefaultTextInterpreter', sty.interpreter, ...
        'DefaultAxesTickLabelInterpreter', sty.interpreter, ...
        'DefaultLegendInterpreter', sty.interpreter, ...
        'DefaultColorbarTickLabelInterpreter', sty.interpreter);
end

% =========================================================================
% 2. 统一坐标轴样式（Nature 极简双轴 / 可选轻微辅助网格 / 图像框）
% =========================================================================
function ax = apply_axes_style_impl(ax, opts)
    if nargin < 2 || isempty(opts), opts = struct(); end
    sty = build_style_struct();

    box_mode   = get_opt(opts, 'box', 'off');     % 默认关闭上/右边框（Nature 风格）
    grid_mode  = get_opt(opts, 'grid', 'y');      % 'off' | 'y' | 'on'
    tick_dir   = get_opt(opts, 'tick_dir', 'out');
    font_size  = get_opt(opts, 'font_size', sty.fs.tick);
    line_width = get_opt(opts, 'line_width', sty.lw.axes);

    set(ax, ...
        'FontName', sty.font_name, ...
        'FontSize', font_size, ...
        'LineWidth', line_width, ...
        'Box', box_mode, ...
        'TickDir', tick_dir, ...
        'TickLength', [0.014, 0.014], ...
        'XColor', sty.colors.dark, ...
        'YColor', sty.colors.dark, ...
        'Color', 'w', ...
        'Layer', 'top', ...
        'TitleFontSizeMultiplier', 1.0, ...
        'LabelFontSizeMultiplier', 1.0);

    % 坐标轴标签字号与字体统一加固
    if ~isempty(ax.XLabel) && isvalid(ax.XLabel)
        set(ax.XLabel, 'FontName', sty.font_name, 'FontSize', sty.fs.label, ...
            'Color', sty.colors.dark, 'Interpreter', sty.interpreter);
    end
    if ~isempty(ax.YLabel) && isvalid(ax.YLabel)
        set(ax.YLabel, 'FontName', sty.font_name, 'FontSize', sty.fs.label, ...
            'Color', sty.colors.dark, 'Interpreter', sty.interpreter);
    end

    % 轻量级辅助网格：不抢夺数据线条视觉层级
    switch lower(char(grid_mode))
        case 'on'
            set(ax, 'XGrid', 'on', 'YGrid', 'on', ...
                'GridColor', [0.72, 0.72, 0.72], 'GridAlpha', 0.28, 'GridLineStyle', ':');
        case 'y'
            set(ax, 'XGrid', 'off', 'YGrid', 'on', ...
                'GridColor', [0.72, 0.72, 0.72], 'GridAlpha', 0.25, 'GridLineStyle', ':');
        case 'x'
            set(ax, 'XGrid', 'on', 'YGrid', 'off', ...
                'GridColor', [0.72, 0.72, 0.72], 'GridAlpha', 0.25, 'GridLineStyle', ':');
        otherwise
            set(ax, 'XGrid', 'off', 'YGrid', 'off');
    end
    set(ax, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
end

% =========================================================================
% 3. 统一左对齐面板标号 + 精简子图标题（天然避让左侧 YLabel，行内严格齐平）
% =========================================================================
function t = set_panel_title_impl(ax, label_str, title_str)
    sty = build_style_struct();
    if nargin < 3 || isempty(title_str)
        full_str = ['\bf' char(label_str)];
    else
        full_str = ['\bf' char(label_str) '\rm  ' char(title_str)];
    end
    t = title(ax, full_str, ...
        'FontName', sty.font_name, ...
        'FontSize', sty.fs.title, ...
        'FontWeight', 'normal', ...
        'Color', sty.colors.dark, ...
        'Interpreter', sty.interpreter);
    if isprop(ax, 'TitleHorizontalAlignment')
        ax.TitleHorizontalAlignment = 'left';
    end
end

% =========================================================================
% 4. 独立面板角标辅助函数（按相对坐标置于左上角外部或内部）
% =========================================================================
function h = add_panel_label_impl(ax, label_str, dx, dy)
    sty = build_style_struct();
    if nargin < 3 || isempty(dx), dx = -0.11; end
    if nargin < 4 || isempty(dy), dy = 1.06;  end
    h = text(ax, dx, dy, char(label_str), ...
        'Units', 'normalized', ...
        'FontName', sty.font_name, ...
        'FontSize', sty.fs.panel, ...
        'FontWeight', 'bold', ...
        'Color', sty.colors.dark, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom', ...
        'Clipping', 'off', ...
        'Interpreter', sty.interpreter);
end

% =========================================================================
% 5. 无框清爽科研图例样式
% =========================================================================
function lgd = style_legend_impl(lgd, varargin)
    sty = build_style_struct();
    set(lgd, ...
        'FontName', sty.font_name, ...
        'FontSize', sty.fs.legend, ...
        'TextColor', sty.colors.dark, ...
        'Box', 'off', ...
        'Color', 'none', ...
        'Interpreter', sty.interpreter, ...
        'AutoUpdate', 'off');
    if isprop(lgd, 'ItemTokenSize')
        lgd.ItemTokenSize = [16, 8];
    end
    if ~isempty(varargin)
        set(lgd, varargin{:});
    end
end

% =========================================================================
% 6. 双格式出版级导出（600 DPI PNG + 矢量 PDF，含安全回退与窗口清理）
% =========================================================================
function files = save_pub_figure_impl(fig, out_dir, base_name, close_fig)
    if nargin < 4 || isempty(close_fig), close_fig = true; end
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    drawnow;

    png_path = fullfile(out_dir, [char(base_name) '.png']);
    pdf_path = fullfile(out_dir, [char(base_name) '.pdf']);

    % 600 DPI 高清位图 PNG
    exportgraphics(fig, png_path, 'Resolution', 600, 'BackgroundColor', 'white');

    % 矢量 PDF（优先 exportgraphics，异常时回退 painters）
    try
        exportgraphics(fig, pdf_path, 'ContentType', 'vector', 'BackgroundColor', 'white');
    catch ME
        warning('plot_style:VectorExportFallback', ...
            'exportgraphics 矢量导出失败 (%s)，改用 print -dpdf -painters。', ME.message);
        print(fig, pdf_path, '-dpdf', '-painters');
    end

    files = struct('png', png_path, 'pdf', pdf_path);

    if close_fig && isvalid(fig)
        close(fig);
    end
end

% =========================================================================
% 7. 感知均匀、色盲友好且灰度单调的科学色图（杜绝 jet/彩虹色图）
% =========================================================================
function cmap = cmap_viridis_impl(n)
    if nargin < 1 || isempty(n), n = 256; end
    anchors = [ ...
        0.2670, 0.0049, 0.3294; ...
        0.2823, 0.1409, 0.4575; ...
        0.2539, 0.2653, 0.5299; ...
        0.2068, 0.3718, 0.5531; ...
        0.1636, 0.4711, 0.5581; ...
        0.1276, 0.5669, 0.5506; ...
        0.1347, 0.6586, 0.5176; ...
        0.2669, 0.7488, 0.4406; ...
        0.4775, 0.8214, 0.3182; ...
        0.7414, 0.8734, 0.1496; ...
        0.9932, 0.9062, 0.1439];
    cmap = interp_colormap(anchors, n);
end

function cmap = cmap_inferno_impl(n)
    if nargin < 1 || isempty(n), n = 256; end
    anchors = [ ...
        0.0015, 0.0005, 0.0139; ...
        0.0874, 0.0446, 0.2248; ...
        0.2582, 0.0386, 0.4065; ...
        0.4163, 0.0902, 0.4329; ...
        0.5783, 0.1480, 0.4044; ...
        0.7357, 0.2159, 0.3302; ...
        0.8650, 0.3168, 0.2261; ...
        0.9545, 0.4687, 0.1199; ...
        0.9876, 0.6453, 0.0399; ...
        0.9644, 0.8439, 0.2734; ...
        0.9884, 0.9984, 0.6449];
    cmap = interp_colormap(anchors, n);
end

function cmap = interp_colormap(anchors, n)
    m = size(anchors, 1);
    x_src = linspace(0, 1, m);
    x_dst = linspace(0, 1, n);
    cmap = zeros(n, 3);
    for ch = 1:3
        cmap(:, ch) = interp1(x_src, anchors(:, ch), x_dst, 'pchip');
    end
    cmap = max(min(cmap, 1), 0);
end

function val = get_opt(s, field, default_val)
    if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
        val = s.(field);
    else
        val = default_val;
    end
end
