# 修正宇宙模型：当前状态

## 已定位的修正目标

DESI DR2 BAO 与未标定 Pantheon+ 给出 `H0*rd = 10096 +/- 67 km/s`。结合独立
SH0ES 距离梯后，需要 `rd = 138.25 +/- 2.12 Mpc`，比 Planck base-LambdaCDM 的
`147.09 +/- 0.26 Mpc` 小 6.01%，相差 4.14 sigma。

## 已否决的一参数候选

首先检验了**重组期电子质量修正模型**：

`m_e(z>50) = (1 + delta_e) m_e0`, `m_e(z<=50) = m_e0`。

它只增加一个主要参数 `delta_e`。本地真实 ACT DR6 + DESI DR2 + 未标定 Pantheon+
一维剖面得到 `delta_e = 0.00484 +/- 0.00243`、`Delta chi2=-4.11`、
`Delta AIC=-2.11`，但盲预测只有 `H0=68.05 +/- 0.33`，与 SH0ES 仍相差
`4.71 sigma`。因此它有轻微统计改善，却没有解决目标异常，已从最终模型候选中否决。

## 本地谱级前向计算

官方 AxiCLASS 已固定在 commit `ae9609e1f96ddebbb6cc8a46de94512514c68781`。
三个完全可复现的计算点为：LambdaCDM、只改变 `m_e`、以及沿公开 ACT+DESI 参数
退化方向联动 `H0/omega_b/omega_c/n_s` 的模型。数值结果见
`results/axiclass_comparison.json`，谱残差见 `results/axiclass_spectral_residuals.png`。

## 当前候选：固定形状轴子型早期暗能量

用 Poulin et al. 2025 的 P-ACT-LBS、未使用 SH0ES 的 MAP 点复现了标准
`V(theta)=m^2 f^2 [1-cos(theta)]^3` 模型：`f_EDE=0.0902`、
`log10(z_c)=3.549`、`theta_i=2.708`、`H0=70.98`。AxiCLASS 得到
`rd=142.42 Mpc`、`H0*rd=10109 km/s`，与独立低红移三角标定完全一致。

公平比较必须使用同一时代 ACT P-ACT-LB2 的 LambdaCDM 锚点，而不是旧 Planck 点。
在当前本地的 ACT DR6 高 ell + DESI DR2 + Pantheon+ + BBN 子似然固定点比较中：

- EDE 相对 LambdaCDM 只有 `Delta chi2=-0.81`；
- 若把 `z_c` 和 `theta_i` 固定并只计一个新参数，`Delta AIC=+1.19`；
- 对标准三参数 EDE，`Delta AIC=+5.19`；
- 论文的完整 P-ACT-LBS 全局拟合为 `Delta chi2=-7`，三参数 AIC 仅 `-1`；
- 论文的不含 SH0ES 剖面预测 `H0=71.0 +/- 1.1`，与留出 SH0ES 相差 `1.37 sigma`。

BBN 不排除该点：`omega_b=0.02273` 相对 DESI DR2 BBN 先验
`0.02218 +/- 0.00055` 正好是 `1 sigma`。主要代价是结构增长：本地计算得到
`S8=0.8294`，相对 ACT+Planck lensing+BAO 的 `0.831 +/- 0.023` 很好，但相对
ACT/Planck lensing x DESI galaxies 的线性尺度 `0.765 +/- 0.032` 已到 `2.01 sigma`，
比当前 LambdaCDM 的 `1.45 sigma` 更差。

加入官方 ACT DR6 v1.2 的 ACT+Planck baseline CMB 透镜重建似然后，固定点 EDE
相对 LambdaCDM 的严格子似然比较改善为 `Delta chi2=-2.63`。固定形状、只计一个
EDE 参数时 `Delta AIC=-0.63`，但标准三参数 EDE 仍为 `Delta AIC=+3.37`。

所以标准 EDE 仍不能称为已被接受或排除。严格固定点数据目前最喜欢的是“固定形状
EDE、无晚期拖曳”。固定点比较只是历史筛选；下面的共同参数剖面才是当前主结果。

## 共同参数剖面：当前主结果

现在已在两种模型中共同剖面 `H0, omega_b, omega_cdm, ln(10^10 A_s), n_s, tau`，
EDE 只额外释放 `f_EDE`，并保持 `log10(z_c)=3.549, theta_i=2.708, n=3`。
使用的真实公开子似然为 ACT DR6 CMB-lite（`600 <= ell_center <= 6500`）、官方
ACT+Planck CMB 透镜 v1.2、DESI DR2 BAO、未标定 Pantheon+、DESI BBN 和
`tau=0.0566+/-0.0058` 先验；拟合完全没有使用 SH0ES。

高精度 AxiCLASS 局部重剖面与标准精度 EDE 最优值的 chi2 只差 `-0.0035`，两侧
局部复核也没有找到更低的 LambdaCDM 基准。最终结果为：

- LambdaCDM：`H0=68.314`、`rd=147.558 Mpc`、`S8=0.8176`、`chi2=183.8260`；
- 固定形状 1pEDE：`f_EDE=0.08956`、`H0=70.945`、`rd=142.513 Mpc`、
  `S8=0.8327`、`chi2=181.6363`；
- `Delta chi2=-2.1897`；固定形状只计一个额外参数时 `Delta AIC=-0.1897`，是
  统计平局，不是新模型证据；
- 若诚实计入标准 EDE 的 `f_EDE, z_c, theta_i` 三个自由参数，
  `Delta AIC=+3.8103`，LambdaCDM 反而更简约；
- 独立论文的不含 SH0ES 后验 `H0=71.0+/-1.1` 对留出的 SH0ES 只差
  `1.37 sigma`，因此 EDE 确实预测性缓和了哈勃张力，而非把 SH0ES 拟合进去。

结论边界很明确：固定形状 1pEDE 是目前的**最小可行修正**，但固定形状来自事后
数据定位，不能当成无代价理论预测；标准 3pEDE 尚未在模型选择上战胜 LambdaCDM。
这个本地似然也不是合作组完整的低 ell + 高 ell 全局似然。统一可复现账本见
`results/common_profile_comparison.json`。

## 模型一致的 unWISE 增长失败检验

ACT 官方 `unWISExLens_lklh` 源码固定在 commit
`6302c30d9e70f8e4ff2d4a84a9977b4471705179`。smoke gate 已通过并诊断清楚：隔离的
CAMB 1.5.4 环境使 2024-06-10 旧提交精确得到 README 的 `-62.16521`；次日上游修复
clustering-redshift cosmology correction 后，当前 commit 的稳定新基准为 `-62.5462`、
`chi2_3x2pt=122.44298`。README 数字陈旧，不是本机环境错误。

现在 AxiCLASS 薄适配也已通过双层门槛。适配只替换官方投影代码的 CLASS 背景接口，
并在线性单绝热模下用带符号几何平均构造 Weyl--物质交叉谱；似然、bandpower、窗口和
协方差均保持官方实现：

- `H(z)`、`chi(z)` 相对 CAMB 最大差 `0.00021%`；
- 三类线性功率谱最大差 `0.292%`；
- 26 个最终 ACT × unWISE bandpower 最大差 `0.0534%`，远低于预注册 `1%` 门槛；
- 固定测试点的求解器 `chi2` 差 `1.403`，是精密协方差对微小谱差的放大，不是接口失配。

随后在共同剖面的 LambdaCDM 和固定形状 1pEDE 宇宙学点上，分别联合剖面 14 个官方
星系偏置、shot noise、magnification 和 `dN/dz` nuisance 参数。保守线性尺度
`ell_gg=100..402`、`ell_kg=51..402` 的结果是：

- LambdaCDM：unWISE 数据 `chi2=36.978`；
- 固定形状 1pEDE：`chi2=33.872`，`Delta chi2=-3.106`；
- 连同官方 nuisance 先验，`Delta(-2 log posterior)=-4.583`，仍温和偏好 EDE；
- 两个优化均收敛，最佳 nuisance 参数没有落在报告的先验边界。

所以这项增长检验**没有否决 1pEDE**，晚期暗拖曳的预注册 gate 继续关闭。这里不能把
`-4.583` 与主剖面 `Delta chi2=-2.190` 直接相加做 AIC：主剖面已有 ACT/Planck
lensing auto，而 XCorr 共享 ACT lensing 模式，尚未纳入两者联合协方差。它目前是独立
失败检验，不是新增模型选择证据。适配账本见 `results/unwise_axiclass_validation.json`，
增长结论见 `results/unwise_growth_summary.json`，完整方案和边界见
`UNWISE_GROWTH_PROPOSAL_ZH.md`。

这个不可相加问题随后已用官方 `ThreeXTwoACTPlanck` 的完整联合协方差解决。它同时包含
ACT/Planck lensing auto、四组 kappa×unWISE 和四组星系自相关。CAMB--AxiCLASS 对照的
全部 bandpower 最大差 `0.247%`，仍通过 `1%` gate。分别剖面 28 个 ACT/Planck
nuisance 后：

- LambdaCDM：联合数据 `chi2=85.256`；
- 固定形状 1pEDE：`chi2=77.945`，`Delta chi2=-7.312`；
- 含 nuisance 先验的 `Delta(-2 log posterior)=-9.155`；
- 把 CMB lensing auto 改用 HMcode、保持线性最优 nuisance 不动后，数据差仍为
  `Delta chi2=-6.058`，方向没有反转。

若用这个联合 3x2pt 项**替换**而不是叠加旧 lensing 项，固定宇宙学点诊断为
`Delta(-2 log P)=-10.414`；对应固定形状 1pEDE 的诊断 AIC 差 `-8.414`，诚实按标准
3pEDE 计数则为 `-4.414`。这把 1pEDE 从“AIC 平局”提升为值得完整重剖面的候选，
但固定点本身还不能证明偏好不是两个端点之间的偶然差异。账本见
`results/unwise_three_x_two_axiclass_validation.json` 和
`results/unwise_three_x_two_growth_summary.json`。

## 不重叠联合似然的连续路径剖面：当前最好结论

现在已沿“LambdaCDM 主数据最优点 → 固定形状 1pEDE 主数据最优点”的连续退化方向取
八个点。在每一点都重新运行高精度 AxiCLASS，删除旧的重叠 lensing 项，并用官方
`ThreeXTwoACTPlanck` 联合协方差重新剖面全部 28 个 nuisance 参数；拟合没有使用
SH0ES。令路径坐标为 `lambda`，其中 `lambda=0` 是 LambdaCDM，`lambda=1` 对应
`f_EDE=0.08956`：

- `lambda=0, 0.25, 0.50, 0.75, 0.90, 1.00` 的联合目标改善依次为
  `0, -2.37, -4.16, -7.22, -9.32, -10.41`；
- `lambda=1.10` 仍为 `-10.35`，`lambda=1.25` 回升到 `-7.87`；
- 因而最低区间被两侧数据点夹住，约为 `lambda=1.0--1.1`，对应
  `f_EDE~0.09`、`H0~71 km/s/Mpc`、`S8~0.833`；
- 五个局部点的二次拟合给 `lambda~1.02`、路径条件宽度约 `0.15`，但最大拟合残差
  为 `0.38`，所以中心值只应解释到上述区间，不能当成边缘化精密测量；
- 直接计算的最佳点相对 LambdaCDM 为 `Delta(-2 log P)=-10.414`，固定形状一参数
  AIC 诊断为 `-8.414`；即使按标准 3pEDE 收取六个 AIC 单位，诊断仍为 `-4.414`。

因此目前可以给出的积极结论是：**在这组不重叠公开数据和保守线性尺度上，无晚期
拖曳的轴子型早期暗能量方向得到连续且有界的偏好；它不再只是 AIC 平局，也不是端点
或扫描边界伪象。** 但这仍是沿一条数据驱动路径的条件剖面，不是对所有共同参数以及
`z_c, theta_i` 的完整联合后验/证据；固定形状还带有事后选择代价。因此可称为“当前
最有希望的修正候选”，还不能称为“已经发现 LambdaCDM 失效”。下一步唯一值得投入的
模型工作是完整 3pEDE 联合后验，而不是增加暗拖曳或其他新参数。统一账本见
`results/unwise_joint_path_summary.json`。

## 条件性修正候选：EDE + 晚期纯动量拖曳

为检验 EDE 的较高增长幅度，已实现
**固定形状轴子 EDE + 晚期暗物质--暗能量弹性动量交换**。交换项不传递背景能量，
只在晚期扰动方程中抑制结构增长。公开作者求解器 `Class_DMDE` 固定在 commit
`cb2adb465aeb84d7ea4acd9ff264d77cbb99664d`；AxiCLASS 的单位映射为
`DMDE_interaction = Gamma_DMDE * (H0/c)^3`。在 `w=-0.9, Gamma=1` 的独立验证点上，
两套代码的 `P(k,Gamma=1)/P(k,Gamma=0)` 在 `0.001--1 h/Mpc` 的 RMS 相对差为
`0.33%`，在 `k>=0.05 h/Mpc` 已低于 `0.01%`。

带官方 ACT+Planck CMB 透镜的细扫显示：

- 严格公开似然（ACT 主 CMB + DESI DR2 BAO + Pantheon+ + BBN + ACT/Planck
  CMB 透镜）最佳为 `Gamma=0`，即数据本身尚不要求拖曳；
- 若仅把尚未公开模型一致似然的 ACT/Planck lensing x DESI galaxies 压缩结果
  `S8=0.765+/-0.032` 当作预测性代理，折中最优为 `w=-0.999, Gamma=0.60`；
- 该条件候选保留 `H0=70.98`、`rd=142.423 Mpc`，并把 `S8` 从 `0.8292`
  降到 `0.7864`；
- 严格数据下它相对 LambdaCDM 为 `Delta chi2=-1.51`，但理论固定 `w`、计
  `f_EDE+Gamma` 两个参数时 `Delta AIC=+2.49`，不受偏好；
- 加入低增长代理后为 `Delta chi2=-3.18`、两参数 `Delta AIC=+0.82`，仍只是一项
  可证伪预测，不是新标准模型。

因此当前修正结论是：晚期拖曳在物理和数值上可行，也没有被真实 CMB 透镜排除，
但公开严格数据不需要它。由于共同剖面的 1pEDE 只是 AIC 平局，不满足“明确胜出”的
预注册门槛，本轮不再增加 `Gamma`。只有在 ACT/Planck x DESI 的数据向量、协方差和
窗口函数可用于非 LambdaCDM 前向计算，且模型一致的增长似然仍偏好 `Gamma>0` 时，
才可升级为优于纯 EDE 的模型。条件性旧账本见 `results/model_revision_summary.json`。

## 最终联合判定：EDE 是候选，不是已确立的新模型

统一、无重复计数的 ACT primary + DESI DR2 BAO + 未标定 Pantheon+ + BBN/tau +
ACT/Planck × unWISE 3x2pt 目标已通过 `0.02` 精度校验，且拟合不含 SH0ES。完全重剖面
LambdaCDM 后，轴子 EDE 已验证点的原始数据改善为 `Delta chi2=-5.776`，含官方
nuisance 校准先验的改善为 `Delta Q=-7.440`。对应 `H0` 从 `68.258` 提高到
`70.945 km/s/Mpc`，声学标尺从 `147.563` 降到 `142.513 Mpc`。

标准 EDE 必须计算 `f_EDE, log10(a_c), theta_i` 三个参数。按原始数据似然计，其
三参数 `Delta AIC<=+0.224`，即统计平局；朴素三自由度显著性仅约 `1.54 sigma`，且
边界问题使这一换算偏乐观。二维形状扫描的 13 个邻点均比中心差，证明中心是有界
局部最小而非扫描边界，但不能把固定形状事后降格成一参数模型。

因此完整结论是：**这项工作找到了目前最值得继续检验的、能够同时提高 H0 且通过
保守增长数据的 axion-EDE 候选；没有找到足以宣告 LambdaCDM 失败或“更准”的新标准
模型。** 晚期暗拖曳仍无数据需求。详见
`results/integrated_joint_model_conclusion.json`。

## 来源

- Varying electron mass and EDE with ACT DR6 + DESI DR2: https://arxiv.org/abs/2508.09025
- AxiCLASS: https://github.com/PoulinV/AxiCLASS
- ACT DR6 extended cosmology: https://arxiv.org/abs/2503.14454
- EDE with ACT DR6 + DESI DR2: https://arxiv.org/abs/2505.08051
- ACT DR6 LambdaCDM parameters: https://arxiv.org/abs/2503.14452
- DESI DR2 BBN prior: https://arxiv.org/abs/2503.14738
- ACT/Planck lensing x DESI growth: https://arxiv.org/abs/2410.10808
- ACT DR6 lensing likelihood: https://github.com/ACTCollaboration/act_dr6_lenslike
- Dark matter--dark energy scattering: https://arxiv.org/abs/2402.08149
- Class_DMDE: https://github.com/fmccarthy/Class_DMDE
