# vivo X500 Pro 相机标定与泡沫板变形测量

## 水瓶实验的 MATLAB 透视补偿

在 MATLAB 中将工作目录设为仓库根目录，运行以下两行即可从 16 张 8K 原图生成校正图，并调用与原 OpenCV 基准相同的 Python DIC 程序对比结果。

```matlab
addpath('water_20261209_17')
S = run_water_matlab();
```

如只需在 MATLAB 中做透视补偿，可在添加路径后调用 [`run_water_matlab_rectification()`](water_20261209_17/run_water_matlab_rectification.m)。固定相机位姿、板面模型、标签尺度和 DIC 算法后，两种校正实现的三组跨中相对下挠最大相差 **0.0000712 mm**。该差值只衡量实现间的一致性。[对比报告与依赖](water_20261209_17/matlab/) · [曲线图](water_20261209_17/matlab/rectification_comparison.png) · [逐组对比数据](water_20261209_17/matlab/comparison.csv)

## DICe 交叉验证与板底中心复测

- [DICe 与自写 DIC 的同图对比](DICe_results_28p7/)覆盖 3 个加载视角和 7 组无载实验，每组有 255 个共同有效位移点。三组中央相对下挠的最大算法差为 **0.0102 mm**。六个移动机位的无载残余位移矢量 RMS 分别为自写 DIC **0.1630 mm**、DICe **0.1631 mm**。两套算法共用同一批校正图，因此仍可能存在共同的几何偏差。
- [板底中心净距复测](water_20261209_17/validation/center_clearance/)记录了从板底中心到底座上表面的净距。手测从 **55.13 mm** 减至 **50.15 mm**，减少 **4.98 mm**。照片中可见前缘中点的净距减少 **5.083 mm**，比手测多 **0.103 mm**（约 **2.07%**）。净距变化包含支承处的移动，与扣除两端位移后的相对下挠分开报告。

## 8192 × 6144 标定与水瓶实验

12 月 9 日 17:10 开始拍摄的 24 张棋盘照片采用 1×、MF 0.52、30 mm 格距。角点覆盖率从旧标定的 41.81% 升至 88.53%。用同一批新图验证，新参数留出误差为 3.81 px，直接将旧内参放大两倍为 69.31 px。分别比较两批各自的留出结果，统一到 4096 像素宽后为 1.718 → 1.904 px。[新标定照片](photo_calibration/) · [新标定与 MATLAB 文件](calibration_20261209_1710/) · [两次标定比较](calibration_20261209_1710/comparison.md)

水瓶和无载零漂实验按支架 AprilTag **实测黑框边长 28.7 mm** 定标。原先按 30 mm 给出的长度乘以 28.7/30。水瓶加载后，正面中央散斑相对支架下移 **5.089 mm**，扣除两端观察带位移后的中央下挠为 **3.222 mm**。左前、右前与正面共用同一无载基准，换视角期间水瓶保持原位。本轮未称瓶重。在同一批实验照片上，新标定将固定标签留出投影 RMS 从旧参数放大后的 **20.72 px** 降至 **2.69 px**。[16 张实验照片](photo_water/) · [水瓶实验结果与复算](water_20261209_17/)

手测板底最低点到底座上表面的净距由 **55.32 mm** 减至 **50.73 mm**，水瓶加载后减少 **4.59 mm**。按实测标签边长 28.7 mm 换算，照片中可见前侧板下边缘的最小净距减少 **4.91 mm**，比手测多 **0.32 mm**。无载时泡沫板略有松动，加载后贴紧支架，读数可能包含坐实位移。[手测记录、对比图与复算方法](water_20261209_17/validation/minimum_clearance/)

## 无载移动相机零漂试验

板与支架保持静止，仅移动手机，7 个机位各拍 4 张。经 MATLAB 逐帧透视补偿后，同一正面机位的短时位移／轴向应变 RMS 为 **0.0070 mm／0.0120%**。六个移动机位相对正面参考的合并 RMS 为 **0.1630 mm／0.5556%**，最大表观中央下挠绝对值为 **0.229 mm**。每个移动机位都有 255/255 个有效位移子区。应变使用与原分析相同的材料点，实测尺度下的名义标距为 **19.13 mm**。[28 张照片](photo_zero/) · [零漂结果与复算](zero_20261209_1824/) · [补偿开关对照](zero_20261209_1824/control/) · [CAD 坐标系相机位姿](zero_20261209_1824/cad_pose_estimation/)

## 4096 × 3072 标定与早期实验

这组参数用于移动手机拍摄的 AprilTag 定位与数字图像相关（DIC）实验。37 张原始 JPEG 的分辨率均为 4096 × 3072，使用 1× 镜头、手动对焦 MF 0.52。标定时在屏幕上显示棋盘，相邻内角点间距为 30 mm。每张照片都取得 9 × 6 个内角点，共 1,998 个观测。

## 数据与结果

| 文件 | 用途 |
| --- | --- |
| [标定照片](calibration_photo/) | 37 个拍摄视角，文件名与外参逐张对应；上传副本移除了 GPS 等元数据，解码像素与原图逐张一致 |
| [泡沫板金属块加载实验](photo_metal_block/) | 69 张实验照片，按正面、左前方和右前方列出加载与未加载的拍摄时段 |
| [金属块和水瓶加载实验](photo_block_water/) | 58 张照片，三个视角都有本轮无载参考 |
| [两种载荷的变形对比](water_analysis/) | 使用 AprilTag 校正相机运动后的板中央位移、弯曲曲线和表观轴向应变，附 MATLAB 脚本 |
| [大金属块和水瓶加载实验](photo_bigblock_water/) | 56 张加载与无载照片，大金属块 1466 g，整瓶水 1060 g |
| [三档载荷的变形对比](bigblock_analysis/) | 24.77 N 下的下挠与应变、相机移动补偿对照，以及与 5.18 N、15.57 N 的逐视角比较 |
| [三档载荷的相机移动补偿开关对比](compensation_comparison/) | 正面、左前、右前三个视角的中央相对下挠及上下层轴向应变，附配对读数和差值图 |
| [intrinsics.mat](calibration_MF052_results/intrinsics.mat) | MATLAB 的相机内参对象、文件名、各视角的旋转、平移及光心坐标 |
| [extrinsics_mm.csv](calibration_MF052_results/extrinsics_mm.csv) | 按照片查找外参和重投影误差，长度单位为 mm |
| [calibration.json](calibration_MF052_results/calibration.json) | 完整精度的内参、畸变、外参以及分组验证结果 |
| [corners.csv](calibration_MF052_results/corners.csv) | 每个内角点的棋盘坐标及其在原图中的像素坐标 |
| [标定说明](calibration_MF052_results/标定说明.txt) | 完整系数、字段和适用条件 |

焦距为 `(fx, fy) = (2987.922, 2990.292) px`。JSON 和角点 CSV 以左上像素中心为 `(0,0)`，主点为 `(2042.808, 1525.531) px`。MAT 文件已转换成 MATLAB 的 `(1,1)` 像素原点，主点为 `(2043.808, 1526.531) px`。JSON 中畸变系数顺序为 `[k1, k2, p1, p2, k3]`。

全部照片的重投影 RMS 为 **1.566 px**，按拍摄顺序分为五组的留出验证 RMS 为 **1.718 px**。角点凸包覆盖图像面积的 **41.8%**，集中在画面中部，靠近四角的畸变校正依赖外推。

![左图为棋盘原点和轴向，右图为角点覆盖，下图为逐张重投影误差](calibration_MF052_results/diagnostics.png)

## 在 MATLAB 中使用

在仓库根目录运行以下代码，需要 Computer Vision Toolbox。

```matlab
S = load("calibration_MF052_results/intrinsics.mat");
disp(S.intrinsics)
i = find(S.fileNames == "IMG_20261209_140718.jpg", 1);
R = S.R_board_to_camera(:,:,i);
t_mm = S.t_board_to_camera_mm(i,:).';
C_mm = S.camera_center_board_mm(i,:).';
```

棋盘原点是面向正立屏幕时最左上的内角点，X 向右、Y 向下、Z 指向屏幕内部。按列向量写，`X_camera = R * X_board + t_mm`，光心在棋盘坐标系的位置为 `C_mm = -R.' * t_mm`。拍摄支架时，保持同一镜头、对焦、分辨率和裁切即可复用内参。每张实验图的相机位姿需根据支架上已知位置的 AprilTag 重新求解。

## 从原图复算

从仓库根目录执行以下命令，复算结果写入 `recomputed/`。脚本使用同目录的 `board_seeds.csv` 粗定位棋盘四角，再从原始 JPEG 细化角点。

```sh
python -m pip install numpy opencv-python-headless==4.10.0.84 matplotlib pillow
python calibration_MF052_results/calibrate.py calibration_photo --square-mm 30 --out recomputed
python calibration_MF052_results/plot_diagnostics.py calibration_photo --results recomputed
```

在 MATLAB 中运行以下两行，可从新结果生成包含内外参的 MAT 文件。

```matlab
addpath("calibration_MF052_results")
load_mf052_intrinsics("recomputed/calibration.json", "recomputed/intrinsics.mat");
```
