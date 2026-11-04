# 算法与边界 / Algorithms and limits

[首页](../README.md) · [English](../README.en.md) · [操作指南](USER_GUIDE.md)

## 1. 前向模型与补偿 / Forward map and inverse compensation

设 `c` 为写入命令坐标，`q` 为固定协议下的读回坐标。标定估计：

```text
q = F(c)
new command c* = inverse(F)(desired readback q*)
```

仿射情形为 `q = A c + b`，补偿为 `c* = inverse(A) (q* - b)`。模型同时包含写入和读回链条的综合影响，仅凭这组图不能将两者误差独立分离。

The model describes the combined write/read chain under a fixed protocol. It does not independently identify physical writing error or an absolute length scale.

输入 XML 到图像像素的换算由 GUI 坐标映射完成。补偿在像素模型中计算，再映射回 XML 单位；共享 512×512 画布不代表 512 nm。

## 2. 图像证据 / Image evidence

- [读取](../stm_image_io.py)：原生通道、元数据和有效像素掩膜；普通彩色图按亮度处理。
- [处理](../stm_calib_processing.py)：在工作副本上做背景校正和划痕修复，保留原始数据；修复位置从定位有效区域中排除。
- [二值定位](../stm_binary.py)：阈值、极性、区域面积及中心计算。
- [融合定位](../stm_auto_detection.py)：多阈值连通域与多尺度 LoG，加上局部对比、曲率、有效邻域、稳定性和合并斑点检查。

融合候选来自图像本身，不按拟合网格“修饰”观测坐标。缺失位置不补成观测。橙色复核候选不参与匹配，方法支持数不解释为置信概率。

Detection uses image evidence, without fabricating missing sites or moving observations toward a fitted grid. Repaired pixels are not recovered measurements.

Gwyddion 平面/划痕步骤调用本地原生库；逐行多项式为带来源说明的 NumPy 移植。算法版本、默认参数和许可见 [Gwyddion 说明](../stm_workbench/third_party/gwyddion/README.md)。

## 3. 匹配与稳健拟合 / Matching and robust fitting

[stm_calibration.py](../stm_calibration.py) 与 [stm_nonlinear.py](../stm_nonlinear.py) 负责：

1. 用计划中心和手选读回中心限制平移关系。
2. 从中心、尺度或点阵结构构造初值。
3. 做允许未匹配的一对一分配，防止一个观测点重复对应多个计划点。
4. 通过 RANSAC / 稳健拟合及迭代分配估计形变。
5. 按最终内点阈值、可靠对应比例和空间覆盖检查结果。

GUI 默认要求至少 40% 计划点得到可靠对应。周期点阵仍可能整周期错配；部分点阵初值使用接近单位仿射的先验，不能保证恢复任意大旋转、严重扭曲或错误的中心。

The 40% criterion is matching coverage, not fabrication yield. Periodic identity is not guaranteed by a small residual.

## 4. 模型选择 / Model selection

| 模式 | 可描述的二维变化 / Scope |
| --- | --- |
| Translation | 整体 XY 平移 |
| Axis scale | 平移及 X / Y 独立缩放，不描述一般旋转/剪切 |
| Similarity | 平移、旋转、统一缩放 |
| Affine | 平移、旋转、各向异性缩放与剪切 |
| Quadratic | 仿射项加正则化二维二次项，包括 XY 交叉项 |
| Auto | 比较仿射和正则化二次模型的空间留出表现 |

自动模式不遍历所有候选模型。二次模型需足够点数和空间覆盖，且空间留出结果有明确改善；单纯训练残差更小不足以启用。手动二次模型未通过验证也会阻止导出。

Spatial holdout validation is conditional on the current correspondences. It is not a substitute for an independent physical write/read.

## 5. 新目标与导出检查 / New targets and export gates

[set_export_targets](../stm_nonlinear.py) 保留原校准并重新计算新目标逆解。[PicoLITH 读写](../stm_picolith.py) 支持 Point / RectArray，导出统一展开为独立 Point。保留显式 Point 顺序、按所选锚点和 Row 轴展开后的顺序，以及关联颜色与操作参数。RectArray 的软件展开约定尚需与仪器实际执行顺序核验。

[目标缩放](../stm_target_scaling.py) 使用原始目标 `p`、其外接框中心 `c` 和比例 `s`：

```text
scaled_target = c + s * (p - c)
command = inverse(F)(scaled_target)
```

因此不是直接缩小已补偿命令。自动缩小搜索一个通过检查、尽量大的比例，不保证全局最大值；中心不可达时可能没有解。

导出检查涉及有限值、重复点、边界、取整碰撞、前向回代、模型有效性，以及适用模型的空间支持约束。检查通过仅代表软件模型允许导出。

Export is validated again after integer quantization. Coordinates are not silently clipped to the canvas boundary.

## 6. 能解决与不能证明 / Capability boundaries

| 问题 | 当前可做 | 仍需的证据或实现 |
| --- | --- | --- |
| 稳定二维平移、缩放、剪切 | 拟合并逆补偿 | 后续独立写入验证 |
| 平滑局部二维弯曲 | 受验证和覆盖约束的二次模型 | 密集可靠测点；任意局部场/TPS 未实现 |
| 部分写点失败 | 允许缺失点，保留未匹配 | 不能用坐标模型保证写入成功或修复已写坏样品 |
| 周期点阵身份不唯一 | 手选中心、编号和对应诊断 | 非对称标记或额外身份参考 |
| 热漂移 | 多帧配准与时间趋势诊断 | 在线观测、时间模型与控制器接口 |
| 蠕变、迟滞 | 局部预运动轨迹生成，帮助固定操作历史 | 参数标定与实时逆模型；低 Bias 非写入和效果未验证 |
| 绝对 nm 精度 | 可使用明确的外部尺寸换算 | 独立物理标尺、读写误差分离与实机计量 |
| 不同设备/协议迁移 | 复用软件方法 | 重新采集本机标定，不能直接承诺旧模型适用 |

These are software capabilities and known limits. No hardware accuracy, quantitative creep improvement, or cross-instrument transfer has been established.

## 7. 复现记录 / Reproducibility

比较算法时应固定原图、通道、处理、中心和容差，同时报告候选数、可靠匹配比例、拟合误差及拒绝原因。不要只报告最好的一次残差。

既有样例的融合模式未达到门槛，二值模式在手动放宽到 4 px 后通过，说明自动化程度和实际识别效果需要分开评价。具体历史参数见 [双语快速说明](Quickstart.zh-en.txt)；测试范围见 [VALIDATION.md](VALIDATION.md)。
