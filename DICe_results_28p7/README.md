# DICe 与自写 DIC 的同图对比

打开 [中文报告](report.html) 即可离线查看结论、三视角挠度曲线和七组无载实验。数据来自 2026 年 12 月 9 日水瓶与零漂照片。2026 年 12 月 12 日使用 [DICe 官方 v2.0 发布包](https://github.com/dicengine/dice/releases/tag/v2.0) 中的 Windows 命令行程序实际运行 10 个独立图像对，原始结果头标识为 v2.0-beta.16。结果包不含可执行程序。

## 水瓶加载

两套算法在相同的 255 个测点上计算位移。每列取三个高度的竖向位移中位数，扣除板长 5%–15% 与 85%–95% 两端观察带代表点的连线，再在 45%–55% 中央带取中位数。下表单位为 mm，向下为正，差值按未舍入的 DICe 结果减自写 DIC 结果计算。

| 视角 | 自写 DIC 相对下挠 | DICe 相对下挠 | 差值 | 85 列挠度曲线的均方根差 |
|---|---:|---:|---:|---:|
| 正面 | 3.2219 | 3.2116 | −0.0102 | 0.0168 |
| 左前 | 3.2794 | 3.2708 | −0.0086 | 0.0169 |
| 右前 | 3.4241 | 3.4167 | −0.0074 | 0.0164 |

![三视角挠度曲线和逐列差值](analysis/water_profiles.png)

[板底中心复测](../water_20261209_17/validation/center_clearance/)的净距变化为手测 4.98 mm、照片前缘中点 5.083 mm。它们可以与正面散斑相对支架的总下移（自写 DIC 5.089 mm、DICe 5.088 mm）对照。单独测量中心无法验证扣除两端位移后的相对下挠。

## 无载移动相机

| 指标 | 自写 DIC | DICe |
|---|---:|---:|
| G1 同机位重复测量的位移矢量 RMS | 0.0070 mm | 0.0083 mm |
| G2–G7 移动机位合并的位移矢量 RMS | 0.1630 mm | 0.1631 mm |
| G2–G7 移动机位合并的表观轴向应变 RMS | 0.5556% | 0.5556% |

![七组无载实验的残余位移和表观轴向应变](analysis/zero_comparison.png)

六个移动机位共有 1,530 个有效位移点、1,458 个应变点。两套算法在相同点上的位移矢量差 RMS 为 **0.0081 mm**，应变差 RMS 为 **0.0464 个百分点**。应变由两套位移使用相同的局部线性拟合计算。两套方法共用标定、尺度和透视校正，算法间的一致性无法排除共同的几何偏差。

[十组对照汇总](comparison.csv) · [逐点数据](analysis/paired_fields.csv) · [沿板长曲线](profiles.csv) · [移动机位合并统计](analysis/pooled_zero.csv) · [原始输出](results/)

## 复核数据

- `results/<组名>/DICe_solution_0.txt` 是逐点原始输出，包含运行参数、坐标、位移和质量字段。同目录保留二进制结果和计时数据。
- `comparison.csv` 为 10 组同点对照。delta 均为 DICe 减自写 DIC，mm 表示毫米，pct 表示百分数，pp 表示百分点。down 为相对支架总下移，bend 为扣除两端基线后的相对下挠。
- `profiles.csv` 为各组 85 列的相对下挠曲线。图在 `analysis/water_profiles.png`、`analysis/zero_comparison.png`。
- `analysis/paired_fields.csv` 为 2,550 个逐点对照，`analysis/quality.csv` 汇总状态、相邻点与两算法的差异。无载 G2–G7 合并值见 `analysis/pooled_zero.csv`。合并 RMS 按所有有效点计算。G1 的同机位重复测量单列。
- `pairs.csv` 记录参考图、目标图与取点文件。`sources.csv` 记录均值图来源和 SHA-256。校正图、自写 DIC 与原始实验说明来自[项目的 d796671 版本](https://github.com/Mengduo-Z/vision-3d-camera-calibration/tree/d79667166c6d0e36d8ac04ee39a164e70a1142f5)。原始 JPEG 及逐帧校正图在该版本仓库中。
- `custom/` 存放项目自写匹配结果。两套算法共同使用原始位移的水平梯度估计应变，标距 160 px。DICe 原始输出采用像素，毫米换算只做一次。应变百分数不再缩放。不要从 DICe 的内部形函数系数直接替换此应变指标。
- `params.xml` 中输出字段使用大写，适用于本次运行版本。使用 `points/` 下的坐标文件时不另设 step_size。各组均未根据算法差值挑选或剔除点。

## 复算

在本目录用 Python 3、NumPy 和 Matplotlib 执行以下命令，即可用已保存的原始结果重算汇总和报告，无需再次启动 DICe。

```powershell
python -B compare.py
python -B verify_fields.py
python -B plot_results.py
python -B make_report.py
```

如需重新运行 DICe，请新建一个空目录，将本包的 `images`、`jobs`、`points`、`custom` 四个目录和所有根目录的 .xml、.csv、.py 文件复制过去。在新目录中运行以下命令，再运行上面的复算命令。指定 DICe 命令行程序的实际路径。脚本会跳过已有输出的组，以保留原始记录。

```powershell
python -B run_cases.py --dice "路径\dice.exe"
```

可以在命令结尾增加 `water_front` 等组名单独试算。verify_fields.py 与报告需要全部十组结果。不同环境下特征初始化的细小数值差异应结合逐点表核实，若改用其他数据，报告中的实验说明和结论需要同步复核。
