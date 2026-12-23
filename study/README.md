# 强杂波下低空目标微多普勒增强与高分辨特征提取

[阅读 PDF](report/现代信号处理课程设计报告_信号增强与高分辨特征提取.pdf) · [编辑 Word](report/现代信号处理课程设计报告_信号增强与高分辨特征提取.docx) · [课程汇报 PPTX](现代信号处理课程设计汇报_信号增强与高分辨特征提取.pptx) · [六组插图](figures/) · [随附数据](data/)

本项目用 Python 生成主路与参考路的实中频回波，完成数字下变频、杂波对消、微多普勒测频与分类。仿真输入全部由程序生成。以下命令均在 `study` 目录执行。

## 课程汇报

汇报共 14 页，逐页附有演讲备注。第 2 至 5 页介绍双通道杂波对消与保幅实验，第 6 至 10 页比较短窗双频估计方法，第 11 至 14 页展示目标分类、独立复验和结论。图表对应报告中的图 1 至图 6，原图见 [figures](figures/)。

## 从头复现

实验使用 Python 3.12，依赖版本见 `requirements.txt`。主程序可独立完成信号生成、接收机校验、算法比较、统计分析与绘图，并为可选的跨语言验证导出测试样本。

```sh
python -m pip install -r requirements.txt
python reproduce.py --compare
```

结果写入 `rerun/data` 和 `rerun/figures`。可通过 `--out` 指定新的输出根目录。`--compare` 将复算结果与随附的 `data` 和 `figures` 中的结果比较。脚本在独立子进程里将数值计算库设为单线程，避免小矩阵计算的并行开销。数值数组比较使用相对和绝对容差 10⁻⁸。用当前环境从空目录重跑时，32 个数值数组全部匹配，14 份 CSV 和 6 张 PNG 逐字节相同。跨平台的线性代数库、字体和绘图版本可能带来末位数值或字形差异。

脚本优先查找已安装的中文 TrueType 字体。若未找到，令环境变量 `CJK_TTF` 指向完整中文 TTF 文件。当前环境使用 Arial Unicode MS 和 Liberation Sans，字体文件未打包。PDF 中已嵌入图中文字，SVG 中保留了文字对象。

以下三个命令分别用于检查报告与数据、用随附数据绘图、从仿真结果中导出 64 点测试样本。

```sh
python verify.py
python figures.py --data data --out rerun/figures
python export_check.py --data data
```

导出程序从 `resolution.npz` 提取对消后的观测序列、信噪比与 Python 频率估计值，写入同目录下的 `short_window.mat`。若使用复算结果，将上面的 `--data data` 改为 `--data rerun/data`。

## 跨语言核验

在 MATLAB 或 GNU Octave 中进入本目录后运行以下命令。脚本读取随附的对消后复数样本，独立完成 OMP、连续拟合与全排列评分，估计时不读取 Python 的答案。

```matlab
verify_short_window()
```

本次实际环境为 GNU Octave 9.4.0，未用 MATLAB 实机执行。6 dB 与 15 dB 两组各有 500 帧，分辨成功数为 385 和 481，两条误差均小于 2 Hz 的帧数为 157 和 360。两套程序在这些输入上逐帧对应。此项检查验证了相同输入上的实现，另用新数据的独立复验见表 7。

## 结果从哪里来

| 正文位置 | 数据或脚本 | 核对方法 |
|---|---|---|
| 表 1、式（1）至（2） | radar.py | 标称谱线、三阶杂波、传播通道、中频调制及数字下变频 |
| 图 1 | enhancement.csv、psd.csv | 128 点测试记录，500 次独立抽样。功率先线性平均后转为分贝 |
| 图 2、表 3 | training.csv、gain.csv | 各训练前缀共用测试记录。相干增益另取图 1 的信号 |
| 图 3、表 4 | resolution.npz | 15 dB、首条记录、起始 64 点。用 pursuit 计算网格初值 |
| 图 4、表 5 | ablation.csv、omp_paired.csv | 直接寻峰、子空间估计、两种初值与连续拟合的同帧对照 |
| 图 5 | frequency.csv、rmse.csv、gap.csv | 固定 2 Hz 误差限，另在随机间隔组采用真实间隔的一半 |
| 图 6、表 6 | classification.csv、labels.csv | 分开记录校准、测试、两类判决与前端对消开关 |
| 表 7、共享权值 | confirm.csv、shared.csv | 新随机序列，独立复验每个信噪比 1 000 帧。共享权值组采用独立的无目标记录 |
| 第 4.1、4.4 节 | ddc.npz、short_window.mat | 用无噪中频信号与已知的 12 Hz 本振偏差验证下变频，对 64 点观测独立实现频率估计 |

### 试验组织与字段

- `radar.py` 实现接收、滤波、频率估计、联合拟合和分类特征。`experiments.py` 生成主数据。`stats.py` 汇总区间与配对差。`controls.py` 独立补算矩形窗寻峰、纯 OMP 和共享权值对照。`confirm.py` 产生独立复验。
- 主种子为 20261224。每条记录按“主种子、实验编号、试验序号”生成独立随机流。编号 1 为训练扫描，2 为标称频率估计，3 为频率随机化，10、11 为分类校准，20、21 为分类测试，41 为共享权值，50、51 为共享权值的测试，98 为独立复验。信噪比变化时复用同一基础噪声，窗口长度变化时取同一记录的前缀。不能将多列或多个窗口合并为独立样本。
- `resolution.npz` 的 signals 依次按信噪比、试验序号、信号种类、采样点索引。信号种类为主路输入、消杂波输出和无噪目标。freq、amp、errors 的后三个维度为窗长、方法、谱线。方法顺序见 `stats.py` 的 methods。errors 是最优一一配对后的绝对误差。谱线顺序为 40、180、191、−100 Hz。
- `control.npz` 存放矩形窗直接寻峰与未细化的 OMP。拟合单独比较 TLS-ESPRIT 初值、OMP 初值与同时尝试两者后取较小残差三种方式。后两者在标称 15 dB、64 点时均为 481/500，因此正文采用仅需一个初值的 OMP 联合拟合。双初值的附加对照见 paired.csv。搜索没有使用真实频率或真实频差。
- `classification.npz` 中 calibration 为校准集，scores 为独立测试集。类别顺序为飞鸟、无人机。特征顺序为原始单峰、原始频带、对消后单峰、对消后频带。对每种条件遍历校准集全部相邻不同特征的中点，以两类正确数之和最大为准，并列取按大小排序后中间位置的候选阈值。整个测试阶段阈值冻结。远端区去噪使用频点总和减去噪声估计，不对负值截断。
- 每条频率或分类记录的测试窗口之前有 7 点卷积历史，另有接收机保护区。常规训练时长为 1.024 秒。报告所称 64、96、128 ms 均指测试观察时长。频率测量给定四阶，分类只依赖观测的功率谱。实测目标参数分布、参考路目标泄漏与多目标场景不在本次模拟范围内。

## 编辑与排版

正文源文件为 [manuscript.txt](manuscript.txt)，公式采用 LaTeX 记法。[课程模板](../materials/现代信号处理课程报告模板.docx) 位于仓库的 `materials/` 目录，仅在重新排版时使用。使用 `python build_report.py` 可按课程模板重新生成带原生公式的 Word 和带矢量图的 PDF。需另安装 Pandoc 和 LibreOffice，并使 `pandoc` 和 `soffice` 在命令行可用。当前环境使用 Pandoc 3.1.11.1 与 LibreOffice 26.8 开发版。Linux 排版使用 Noto Serif CJK SC、Noto Sans CJK SC 与 Liberation Serif 字体替代宋体、黑体和 Times New Roman。固定分页以随附 PDF 为准。

重排会更新 `report` 中的同名文件，填写封面信息前可将个人版本另存。封面日期为 2026 年 12 月。课程号、姓名、学号、教师与专业班级留空。

写作和制图参考 [nature-skills](https://github.com/Yuan1z0825/nature-skills) 的 nature-writing 与 nature-figure。图宽按课程模板设为 146 mm，最低图中文字字号为 7.15 pt。六组图均提供嵌字 PDF、文字可编辑的 SVG、600 dpi PNG。
