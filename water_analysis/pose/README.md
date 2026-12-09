# 水瓶与金属块实验的相机位姿

58 张图均检测到实物竖牌 ID 2、4、6、0，分别位于正视图的左上、左下、右上和右下。以 ID 2 的黑框中心为原点，X 沿上边向右，Y 沿左边向下，Z 指向支架内部。使用前次金属块实验估计的固定竖牌地图和实测 30 mm 黑框，以及 MF 0.52 的相机标定。单次解码的 ID 583 等额外检测只保留在观测表中。

- `tag_corners.csv` 保存 MATLAB `readAprilTag` 检出的原图和去畸变像素角点，左上像素中心为 (1,1)。
- `camera_poses.csv` 以每张原图 16 个竖牌角点的原像素重投影误差最小化，给出从支架到相机的旋转 R、平移 t 和支架坐标系的光心 C。采用列向量，Xcam = R × Xrig + t，C = −Rᵀ × t，长度单位为 mm。
- `group_poses.csv` 给出六个可观察拍摄状态的平均光心和光轴方向。光轴水平角向右为正，俯角向下为正。
- `relative_pose_check.csv` 比较同一视角有块与无块时各角点的组中位重投影残差矢量。差分 RMS 左前 0.45 px、正面 0.44 px、右前 0.36 px。全部竖牌角点总重投影 RMS 为 2.76 px。这些值衡量固定地图与图像的一致性。

`run_water_pose` 逐帧解算，并调用 `run_water_rectification` 重采样侧面。后者从 `../reference/plane.json` 读取前次实验的观测面、轴向和比例，以 0.125 mm/px 生成 2313 × 481 的灰度图。与之前网格相比，左右各扩 8 mm，上下各扩 12 mm；左上像素中心的平面坐标为 (−13, −19) mm。`../rectified/grid.json` 和 `../rectified/manifest.csv` 给出网格参数及每帧使用的位姿文件名。

在 MATLAB 中从 `water_analysis` 目录运行 `run_water_pose`，默认从仓库中的 `photo_block_water` 和 `calibration_MF052_results` 读取输入。要比较固定相机假设，可调用 `run_water_rectification(photoDir,outDir,true)`，该调用将每个视角固定为其首张无载图的姿态，并把数据写入指定输出目录。
