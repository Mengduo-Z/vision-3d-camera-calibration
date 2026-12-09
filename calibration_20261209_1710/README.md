# vivo X500 Pro 单目相机标定

本次标定使用 `../photo_calibration/` 下 2026 年 12 月 9 日 17:10:30 至 17:13:34 拍摄的 24 张原始 JPEG。每张都检出了 9 列 × 6 行内角点，共 1,296 个观测。照片均为 8192 × 6144，EXIF 记录物理焦距 7.0 mm、数码变焦 1×。实验者确认手动对焦为 MF 0.52，屏幕棋盘相邻内角点的间距为 30 mm。

## 内参与畸变

| 参数 | OpenCV | MATLAB |
|---|---:|---:|
| 水平焦距 fx（px） | 6059.350830 | 6059.350830 |
| 垂直焦距 fy（px） | 6058.586905 | 6058.586905 |
| 主点 cx（px） | 4079.714560 | 4080.714560 |
| 主点 cy（px） | 3063.278230 | 3064.278230 |

OpenCV 的左上像素中心为 (0, 0)，MATLAB 为 (1, 1)。采用零轴倾斜的针孔模型，三个径向畸变系数为 `k1 = 0.120054393`、`k2 = −0.494150149`、`k3 = 0.511862214`。切向畸变固定为零。JSON 按 OpenCV 的顺序 `[k1, k2, p1, p2, k3]` 保存完整精度。

## 拟合与验证

新旧标定在同一批照片上的表现，以及按相同分辨率折算的结果，见[两次标定比较](comparison.md)。

| 指标 | 原图像素 |
|---|---:|
| 全部角点重投影 RMS | 3.272 px |
| 五组留出重投影 RMS | 3.808 px |
| 单点误差中位数 / 第 95 百分位 | 2.352 / 5.918 px |
| 逐张拟合 RMS 范围 | 2.235–5.150 px |

角点凸包占整幅图像面积的 88.5%。角点在 1/8 尺寸的图像中粗定位，依据四个象限的黑白次序核对，再回到原始分辨率细化。少数交点在原图中发虚，最大单点误差为 26.72 px，位于 `IMG_20261209_171159.jpg` 的右上内角点。拟合保留了全部照片和角点。

将照片按拍摄顺序分成五组，每轮用四组估计内参，再用留出照片的一半交错角点求姿态，另一半计算误差，最后交换两半。比较六种畸变设置后，三项径向模型的留出 RMS 最低。这里的误差描述棋盘角点的像素重投影偏差，实验中的毫米位移精度还取决于支架位姿、测量平面和像点跟踪。

![左图为棋盘坐标系，右图为角点覆盖，下图为逐张拟合与留出误差](diagnostics.png)

## MATLAB 与逐张外参

在本目录运行以下代码，需要 Computer Vision Toolbox。

```matlab
S = load("intrinsics.mat");
disp(S.intrinsics)
i = find(S.fileNames == "IMG_20261209_171030.jpg", 1);
R = S.R_board_to_camera(:,:,i);
t_mm = S.t_board_to_camera_mm(i,:).';
C_mm = S.camera_center_board_mm(i,:).';
```

面向正立的屏幕，棋盘最左上的内角点为原点，X 向右、Y 向下、Z 指向屏幕内部。最右下内角点坐标为 (240, 150, 0) mm。列向量关系为 `X_cam = R * X_board + t_mm`，相机光心在棋盘系的位置为 `C_mm = -R.' * t_mm`。MATLAB R2024b 使用导出的内外参重投影全部 1,296 点，得到 RMS 3.272320 px。

后续 AprilTag 和 DIC 实验可在相同镜头、对焦、分辨率及裁切条件下复用这组内参。每张实验照片的支架外参应根据该图中固定标签的已知角点重新求解。

## 数据文件

| 文件 | 用途 |
|---|---|
| [intrinsics.mat](intrinsics.mat) | MATLAB 的 cameraIntrinsics 对象、照片名、旋转、平移和光心 |
| [calibration.json](calibration.json) | 完整精度内参、畸变、24 组位姿和六种模型的留出结果 |
| [extrinsics_mm.csv](extrinsics_mm.csv) | 按原文件名查询外参、光心及逐图误差 |
| [corners.csv](corners.csv) | 每个点的棋盘坐标、原图像素坐标、重投影偏差和误差长度 |
| [observations.csv](observations.csv) | 检测脚本输出的 1,296 个角点，用作拟合输入 |

## 从原始 JPEG 复算

在结果目录运行以下命令。Python 依赖为 NumPy、OpenCV（本次使用 4.10.0）、Pillow 和 Matplotlib。

```powershell
python detect_corners.py "../photo_calibration"
python calibrate.py "../photo_calibration" --square-mm 30
python plot_diagnostics.py "../photo_calibration"
```

在 MATLAB 中运行 `export_calibration_mat` 可从同目录的 JSON 重新生成 MAT 文件。
