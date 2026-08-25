# EDE 的模型一致增长检验：unWISE × CMB lensing 接入提案

## 为什么做这一项

共同参数剖面得到的固定形状 1pEDE 预测 `S8=0.8327`，而它与 LambdaCDM 在 AIC 上
基本平局。此时继续加入暗拖曳等参数没有统计依据；更有信息量的下一步是用独立晚期
结构增长数据直接尝试否决 EDE。

ACT 官方已经公开 ACT DR6 / Planck PR4 CMB lensing 与 unWISE 星系的交叉相关和 3x2pt
似然。它包含 bandpower、协方差、binning matrix、透镜修正矩阵、红移分布和传递函数，
比把论文的 LambdaCDM `S8` 后验当高斯代理更接近所需的模型一致检验。

## 固定版本和资源

- 源码：`repositories/unWISExLens_lklh`
- 固定 commit：`6302c30d9e70f8e4ff2d4a84a9977b4471705179`
- 代码版本：`1.0.2`；数据版本：`1.0`
- 许可证：BSD-2-Clause
- 官方数据包：`1,506,924,510` bytes，SHA-256
  `1b2d1563c5eb548ca6488ed8d60c5260d9e110b743a2e3a84620cfe46fbb6570`；
  解压后约 `3.9 GB`
- 当前 g53：224 个逻辑 CPU、503 GiB RAM（324 GiB available）、项目盘约 9.4 TiB 可用
- 源码仅约 732 KiB；下载和解压数据的磁盘成本相对项目盘可忽略

## 当前兼容性障碍

官方版本只兼容 CAMB，而 EDE 前向模型在固定 commit 的 AxiCLASS 中。不能把 CAMB 的
LambdaCDM 非线性谱悄悄替代 EDE 谱，否则所谓“模型一致”检验不成立。

好消息是 CAMB 耦合主要集中在两个接口：

1. `cosmo_from_camb` 提供 `H(z)`、`chi(z)`、`z(chi)`、`Omega_m`、`h` 和最后散射面距离；
2. Cobaya provider 提供 Weyl--Weyl、Weyl--非中微子物质、物质--物质的
   `P(k,z)` 插值器以及 CMB 谱。

似然的 Limber 积分和 `P(k,z)` 插值类本身不是 CAMB 专用，因此可做一个薄的 AxiCLASS
适配层，不需要重写数据似然。

## 分阶段实现和停止条件

1. 下载官方 v1.0 数据，记录 URL、字节数和 SHA-256；在原始 CAMB 路径复现官方单点
   `log-posterior=-62.1652`。若复现误差超过 `0.02`，停止模型扩展并先修环境。
2. 先做 LambdaCDM 的 AxiCLASS 适配层。用相同参数比较 CAMB 与 AxiCLASS 的背景距离、
   三类线性 `P(k,z)` 和最终 bandpower；要求背景差低于 `0.1%`、线性尺度 bandpower
   差低于 `1%`。未通过时不能运行 EDE。
3. 为避免非线性和重子反馈模型依赖，第一轮只使用官方允许的 `use_linear_theory=true`
   并进一步缩小 `ell` 范围，不扩展到未经验证的尺度。
4. 在固定的 LambdaCDM 与 1pEDE 共同剖面最优点上分别剖面星系偏置、shot noise、
   magnification 和 `dN/dz` nuisance 参数，报告增长数据的 `Delta chi2`，不使用 SH0ES。
5. 预注册判据：若增长数据使 EDE 相对 LambdaCDM 恶化 `Delta chi2 > 4`，或要求相对
   EDE 预测的振幅偏移超过 `2 sigma`，则 EDE-alone 失败，才允许检验已实现的晚期纯动量
   拖曳；否则保持最小模型，不增加 `Gamma`。

## 预计成本

数据下载约 1.51 GB。官方单点安装测试预计分钟级；AxiCLASS 每个谱点已有约几十秒的
实测成本。固定两个宇宙学点并只剖面快速 nuisance 参数预计小时级，而不是重新做完整
高维 MCMC。只有固定点检验值得继续时，才进入昂贵的共同宇宙学参数重剖面。

## 2026-08-24 官方 smoke test 状态

数据下载、归档校验、初始化、协方差读取和完整 CAMB 单点评估均已跑通。为兼容当前
SciPy，包装器只增加等价别名 `cumtrapz = cumulative_trapezoid`，并把 Astropy / Matplotlib
缓存限制在项目目录。结果文件为 `results/unwise_official_point.1.txt`。

README 的 `log-posterior=-62.1652` 已经精确复现，但它属于旧代码而非当前代码：

- 在独立的 Python 3.11、CAMB 1.5.4、NumPy 1.26.4、SciPy 1.13.1 环境中，
  2024-06-10 commit `a5ee1496aa8a0145e235db64ebfc19f856c7fcf1` 得到
  `-62.16521`，与 README 只差 `0.00001`；
- README 写入后的 2024-06-11 commit `8ed5bff22a5b51c6750427f28e20c45e4ae0197f`
  明确修复了 clustering-redshift cosmology correction；后续还修复了 lensing correction；
- 当前 commit `6302c30d...` 得到新基准 `-62.5462`、`chi2_3x2pt=122.44298`；
  CAMB 1.5.4 与 1.5.5 给出相同结果。

所以偏差 `0.381` 的来源是上游代码修正后 README 数字未更新，而不是本地环境漂移。
第一阶段 gate 已通过：旧提交复现旧基准，当前修正代码有稳定新基准。完整账本见
`results/unwise_smoke_comparison.json`，包装器为 `run_unwise_official_smoke.py`。

## 2026-08-24 AxiCLASS 适配与增长结果

第二阶段适配 gate 已通过。AxiCLASS checkout 固定在
`ae9609e1f96ddebbb6cc8a46de94512514c68781`，独立 worktree 只修正其当前 wrapper 中
`get_Weyl_pk_and_k_and_z` 仍索引旧键 `d_m` 的一行兼容问题为现行 `d_tot`。薄适配层
`unwise_axiclass_adapter.py` 没有改动官方 likelihood、数据向量、窗口或协方差。

同一 LambdaCDM 点的交叉验证结果：背景最大差 `0.00021%`，三类线性功率谱最大差
`0.292%`，最终 26 个 bandpower 的总体 RMS 差 `0.0294%`、最大差 `0.0534%`。
完整账本为 `results/unwise_axiclass_validation.json`。AxiCLASS 旧输入 parser 无法安全
接收 256 项 `z_pk` 字符串，因此两边统一使用 `Nz=64`；CLASS 的内部时间采样独立控制，
最终 bandpower 对照已经覆盖这一选择。

第四阶段也已完成。在固定的主剖面宇宙学点上分别剖面 14 个 ACT × unWISE nuisance：

- LambdaCDM：数据 `chi2=36.9779`，含 nuisance 先验的 `-2 log posterior=47.2600`；
- 固定形状 1pEDE：数据 `chi2=33.8721`，含先验为 `42.6767`；
- EDE 相对差分别为 `-3.1058` 和 `-4.5833`。

因此预注册失败条件 `Delta chi2 > 4` 没有触发；数据方向相反，温和偏好 EDE。晚期
`Gamma` 不开放。结果为 `results/unwise_growth_summary.json`。由于该 XCorr 与主剖面的
ACT lensing auto 共享模式却没有联合协方差，这个差值只用于失败检验，不能直接加入
主剖面的 AIC 或宣称联合显著性。进一步升级必须使用完整 3x2pt 联合协方差，或选择与
现有 lensing auto 不重叠的增长数据。

## 联合 3x2pt 协方差升级

为消除 XCorr 与主剖面 ACT lensing auto 的模式重叠，已进一步接入官方
`ThreeXTwoACTPlanck` 联合协方差。它的 CAMB--AxiCLASS 全带功率最大差为 `0.247%`；
账本是 `results/unwise_three_x_two_axiclass_validation.json`。

在同两个固定宇宙学点上剖面 28 个 ACT/Planck nuisance 后，LambdaCDM 与 1pEDE 的
联合数据 chi2 分别为 `85.256` 和 `77.945`，即 `Delta chi2=-7.312`；包含 nuisance
先验后差为 `-9.155`。HMcode CMB-lensing 敏感性检查在原 nuisance 最优点给出
`Delta chi2=-6.058`，比线性透镜弱 `1.254`，但没有改变方向。

用联合项替换旧 lensing 项的固定点诊断总差为 `-10.414`，但宇宙学参数尚未在新联合
似然下重剖面，所以不能把诊断 AIC 当最终发现统计量。当前结论是升级 1pEDE 的优先级，
继续关闭暗拖曳 gate，并把下一项昂贵工作限定为联合宇宙学参数重剖面/后验，而不是再
增加新物理参数。统一结果见 `results/unwise_three_x_two_growth_summary.json`。

## 连续路径重剖面结果

为先检验固定点差异是否真能在联合似然中延续，已沿两个主数据最优点之间的连续路径
取 `lambda=0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.25`。每一点删除旧 lensing 项，
并重新剖面 28 个官方 nuisance。相对 LambdaCDM 的联合目标差依次为
`0, -2.368, -4.162, -7.218, -9.317, -10.414, -10.348, -7.872`。

这同时通过两个更强的判据：偏好从 `lambda=0` 连续发展，而非只存在于事后端点；并且
在 `lambda>1.1` 后反转，最低区间没有贴住扫描边界。最佳区间对应
`f_EDE~0.09, H0~71, S8~0.833`。局部二次近似给路径条件宽度
`sigma(f_EDE)~0.013`、`sigma(H0)~0.39 km/s/Mpc`，但拟合残差 `0.38`，这些只是
一维条件尺度，不是边缘化误差。

所以模型决策更新为：无拖曳固定形状 EDE 已从“值得重剖面”升级为“通过连续、有界
路径检验的首选候选”；暗拖曳 gate 仍关闭。正式替代 LambdaCDM 仍要求变化全部共同
宇宙学参数及 `f_EDE, z_c, theta_i` 的完整联合后验或 evidence。路径账本为
`results/unwise_joint_path_summary.json`。

## 主来源

- 官方 likelihood：https://github.com/ACTCollaboration/unWISExLens_lklh
- NASA LAMBDA 数据说明：https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_xunwise_info.html
- Farren et al. 2024：https://arxiv.org/abs/2409.02109
- Farren et al. 2023：https://arxiv.org/abs/2309.05659
