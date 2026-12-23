# 强杂波下低空目标微多普勒增强与高分辨特征提取

重庆大学《现代信号处理》课程设计

**[阅读报告 PDF](study/report/现代信号处理课程设计报告_信号增强与高分辨特征提取.pdf)** · [下载 Word](study/report/现代信号处理课程设计报告_信号增强与高分辨特征提取.docx) · [课程汇报 PPTX](study/现代信号处理课程设计汇报_信号增强与高分辨特征提取.pptx) · [六组插图](study/figures/) · [实验与复现说明](study/README.md)

当地物杂波功率比目标高 25 dB 时，短时间内还能分清相距 11 Hz 的两条旋翼边带吗？本项目用双通道仿真回波检验这一问题。接收机先用四级多级维纳滤波器（MWF）对消相关杂波，再从残差中逐条寻找谱线，联合估计频率与复幅度。区分无人机与飞鸟时，接收机直接统计远端边带能量。

## 主要结果

下表给出输入信噪比为 15 dB 时的仿真结果。频率估计给定四条谱线，分类时无需预先给定谱线数。

| 任务 | 实验条件 | 结果 |
| --- | --- | --- |
| [杂波对消](study/data/enhancement.csv) | 128 ms，500 帧 | 平均信干噪比由 −24.84 dB 升至 10.82 dB |
| [双频分辨](study/data/ablation.csv) | 64 ms，500 帧，间隔 11 Hz | 矩形窗寻峰成功率为 27.8%，正交匹配追踪（OMP）联合拟合为 **96.2%** |
| [独立复验](study/data/confirm.csv) | 64 ms，重新生成 1 000 帧 | OMP 联合拟合成功率为 **94.7%**，比 TLS-ESPRIT 高 22.2 个百分点 |
| [目标分类](study/data/classification.csv) | 128 ms，两类各 500 帧 | 正确判别 **999 / 1 000** 帧 |

[![短窗双频估计。左图比较不同信噪比下的分辨成功率，右图比较两条边带中较大的绝对误差分布。](study/figures/Fig4_resolution.png)](study/figures/Fig4_resolution.pdf)

图 4　每次试验对同一帧回波比较三种方法。两条边带的绝对误差均小于 5.5 Hz 记为分辨成功。左图误差线表示 95% Wilson 置信区间，右图虚线标出误差门限。

## 从仓库根目录复现

使用 Python 3.12，建议在独立虚拟环境中安装依赖。只核查现有报告、图片和数值时，运行前三行即可。

```sh
cd study
python -m pip install -r requirements.txt
python verify.py
python reproduce.py --compare
```

最后一条命令重新生成回波、统计表和插图，并与随附数据比较。输出写入 `study/rerun/`。绘制中文图表需安装中文字体，也可将 `CJK_TTF` 指向本机的中文 TTF 文件。重排 Word 和 PDF 另需 Pandoc 与 LibreOffice。详见[复现与排版说明](study/README.md)。

## 文件索引

| 位置 | 内容 |
| --- | --- |
| [正式报告](study/report/) · [正文源稿](study/manuscript.txt) | 可编辑 Word、含矢量图的 PDF、公式和表格源稿 |
| [课程汇报](study/现代信号处理课程设计汇报_信号增强与高分辨特征提取.pptx) | 14 页幻灯片，含 6 组实验图、3 张可编辑表格和逐页演讲备注 |
| [核心算法](study/radar.py) · [实验设计](study/experiments.py) · [复现入口](study/reproduce.py) | 信号生成、接收机处理、频率估计、分类及批量实验 |
| [实验数据](study/data/) · [制图脚本](study/figures.py) · [插图](study/figures/) | 逐帧数组、统计表、PDF、SVG 和 600 dpi PNG |
| [跨语言核验](study/verify_short_window.m) | 用 MATLAB 或 GNU Octave 独立核对短窗估计，已在 GNU Octave 中验证 |
| [课程资料](materials/) | 四章讲义和 Word 排版模板 |
| [历史实验](archive/) | 初版报告与汇报、MATLAB 工程和实验复核记录 |
