# 强杂波下无人机与飞鸟的短时微多普勒分析

[报告 PDF](report/现代信号处理课程设计报告_修订版.pdf) · [可编辑 Word](report/现代信号处理课程设计报告_修订版.docx) · [原结果与图表审查](review.md) · [六组图](figures/)

本目录保留早期复核实验。当前研究及正式报告见 [study](../../study/README.md)。以下命令均从 `archive/revision/` 执行，原 MATLAB 工程位于 [matlab_sim](../matlab_sim/)，重排报告时使用[课程模板](../../materials/现代信号处理课程报告模板.docx)。

## 使用随附存档重画图或排版

Python 3.12 环境已验证。用于汇总和绘图的包为 NumPy、SciPy 和 Matplotlib。排版另需 python-docx、lxml、PyMuPDF、Pandoc 与 LibreOffice 的 soffice 命令。各 Python 包版本记录于 requirements.txt。当前环境的 Pandoc 为 3.1.11.1，LibreOffice 为 26.8 开发版。

```sh
python -m pip install -r requirements.txt
python summarize.py
python figures.py
python build_report.py
python verify.py
```

1. `summarize.py` 从 MAT 文件重新计算分类正确率、区间、配对差及分批误差，并对五个原实验和新增结果做一致性检查。输出在 `data/`。
2. `figures.py` 使用 Python 的 Matplotlib 从原始数组出图，每组同时生成 PDF、SVG 和 600 dpi PNG。若未自动找到中文字体，将环境变量 `CJK_TTF` 指向本机完整中文 TrueType 字体的路径。本次使用 Arial Unicode MS 与 Liberation Sans，字体文件不随包分发。SVG 使用文字对象，换机查看时可选用嵌入字体的 PDF。
3. `build_report.py` 根据 `manuscript.txt`、原课程模板和新图排版。公式由 Pandoc 转为 Word 原生公式，表格可编辑。PDF 用 LibreOffice 导出后在相同位置嵌入矢量图。Linux 导出使用 Noto Serif CJK SC、Noto Sans CJK SC 和 Liberation Serif 作为替代字体。原稿 Word 指定宋体、黑体和 Times New Roman。
4. 报告正文针对随附数据写作，构建前核对关键数字。自行改参后应同时更新文字、图注和核对条件。重新执行排版会覆盖 `report/` 中的同名文件，若已在 Word 填写个人信息，请将个人版本另存。

## 从随机信号重新仿真

在 MATLAB 或 GNU Octave 的命令窗口中进入本目录，按需执行下列入口。新计算默认写入 `rerun/`，不会覆盖报告存档。实际运行环境为 Octave 9.4.0，OpenBLAS 单线程。MATLAB 无可用许可证，未验证 MATLAB 实机执行。

```matlab
run_revised(300)
check_tail()
run_archive_check()
```

- `run_revised` 包含独立训练与测试的 16 抽头对比、完整中频接收链的 7 组试验。第二个参数可指定输出目录。小规模通路检查可用 `run_revised(3,'smoke')`，整组图表要求每组 300 次。
- `check_tail` 在 16 dB 白噪声下追加 6 000 次给定阶数的双频估计，记录四条估计频率和匹配误差。多项式根与 MUSIC 展示网格无关，前 10 帧以两种网格交叉核对。
- `run_archive_check` 依次运行原项目实验 1 至 5，仅用于复核初版，结果存入 `rerun/legacy_check/`。旧实验 2 在短训练时会出现奇异矩阵警告，原因见审查记录。Octave 兼容函数只在该入口执行期间加入搜索路径。不要把 `octave_compat` 全局加入 MATLAB 路径。

若在命令行调用 Octave，可执行以下命令。

```sh
OPENBLAS_NUM_THREADS=1 octave -qf --eval "run_revised(300); check_tail(); run_archive_check()"
python summarize.py --data rerun
python figures.py --data rerun --out rerun/figures
```

复算图 3、5、6 读取指定目录的新实验数据。图 1、2、4 固定使用 `../matlab_sim/results` 中的原存档，便于追溯正文的历史示例。如未运行原实验复核，比较表采用已随包提供的 `data/legacy_check`。跨软件的同一种子不保证随机序列相同，比较时应检查概率、误差分布和区间。

## 数据索引

| 文件 | 内容 |
|---|---|
| `data/archive_comparison.csv` | 五个原实验的存档与 Octave 重跑指标 |
| `data/holdout.mat`、`training.csv` | 300 次试验 × 8 种训练长度 × 4 种算法，均值和配对差均按分贝计算 |
| `data/chain.mat`、`trial_data.csv` | 300 次 × 7 个场景 × 2 种观测长度，保存频率、真幅度、判决量和估计误差 |
| `data/rates.csv` | 各任务成功数、分母、百分比与双侧 95% Wilson 区间 |
| `data/paired.csv` | 加长观测或更换规则的逐帧得失，差值和区间均以百分点表示 |
| `data/tail.mat`、`tail_trials.csv`、`tail_batches.csv` | 16 dB 双频估计的 6 000 次追加试验及 20 组分批统计 |

`chain.mat` 的 `Q` 最后一维与 `cols` 一一对应。组别依次为标称无人机、标称飞鸟、6 dB 无人机、6 dB 飞鸟、边带幅度减半的无人机、变参数无人机和变参数飞鸟。除第 3、4 组外均为 15 dB。名义杂信比为 25 dB。64 点与 128 点来自同一测试记录，半幅与标称无人机共用随机序列，不能把 4 200 个窗口当成独立试验。

`class_uav` 和 `peak_uav` 为两种规则的无人机判定标志，取值 1 代表判无人机。飞鸟正确率按 0 计数。`order_ok` 和 `all_ok` 分别代表阶数与全谱恢复成功。`err1…4` 和 `a1…4` 是给定真实阶数后按真值顺序匹配的绝对频率误差与 APES 估计幅度。飞鸟第 4 条线和双频专用指标无定义，保留 NaN。少于两条估计谱线时边带功率为零，分贝比值记为 −Inf，按双阈值规则判为飞鸟。

原项目种子为 20261223。训练长度扫描偏移量为 101，7 组完整接收链依次为 111、112、113、114、111、121、122，追加试验为 150。生成模拟数据只需本地代码，不调用在线服务。
