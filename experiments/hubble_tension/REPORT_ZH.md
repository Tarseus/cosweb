# 哈勃张力复算与稳健性检验

## 结论

本仓库独立复算出一个当前基线宇宙学模型无法自洽解释的观测现象：**在平直六参数
$\Lambda$CDM 下，早期宇宙 CMB 推断的膨胀率与本地距离梯直接测量不相容。**

- 官方 SH0ES 完整 3492 方程距离梯：$H_0=73.04\pm1.01$ km s$^{-1}$ Mpc$^{-1}$。
- Planck 2018 基线 $\Lambda$CDM：$H_0=67.4\pm0.5$ km s$^{-1}$ Mpc$^{-1}$。
- 高斯独立误差下，两者相差 **5.02$\sigma$**（双侧 $p=5.21e-07$）。
- 从逐超新星表与完整统计+系统协方差重新拟合得到 $H_0=73.42\pm1.01$、
  $\Omega_m=0.334\pm0.018$，与独立的官方矩阵表示一致。

这证明的是**标准基线模型与两类数据不能同时成立**，不是已经证明某一种新物理；张力也不是
FLAMINGO 自身内部统计量，而是模型的早期宇宙标定与晚期直接测量之间的后验预测失败。

## 稳健性结果

红移/样本切分中最弱的 Planck 张力仍为 5.20$\sigma$。逐个删除 43 个校准
SN 后，$H_0$ 范围为 72.81--73.62；逐个删除 20 个巡天后，范围为
73.22--73.93 km s$^{-1}$ Mpc$^{-1}$。因此结果不是由单个
校准宿主或单个巡天驱动。对应最弱张力分别为 4.80$\sigma$ 和
5.15$\sigma$。完整统计+系统协方差被用于所有拟合。

把距离积分的 Gauss--Legendre 节点从 48 加倍到 96、$\Omega_m$ 后验网格从 241 加密到
481 后，$H_0$ 只变化 2.125e-11 km s$^{-1}$ Mpc$^{-1}$，
$\Omega_m$ 只变化 -3.307e-12；数值误差远小于观测误差。

更新的 ACT DR6 CMB 功率谱结合 CMB lensing 与 DESI Y1 BAO 得到
$H_0=68.22\pm0.36$，与本地完整距离梯相差
4.51$\sigma$。ACT DR6 还报告所检验的扩展模型没有显著优于基线 $\Lambda$CDM。
JWST 对 Cepheid、TRGB 与 JAGB 的交叉检查也没有发现足以产生 0.18 mag 张力的 HST 距离偏差。

## 方法

逐超新星拟合对校准 SN 使用 Cepheid 距离模数，对哈勃流 SN 使用
$d_L=(1+z_{hel})cH_0^{-1}\int_0^{z_{HD}}dz/E(z)$，并在每个 $\Omega_m$ 上解析边缘化
绝对星等与 $-5\log_{10}H_0$。官方距离梯则直接对 $Y=L^T\theta$ 做带完整协方差的广义
最小二乘。逐组剔除检验固定 $\Omega_m=0.3344$，只检验距离梯截距是否被
单一数据组主导。

## 可复现性

- 官方 DataRelease checkout: `c447f0fea703fcd0fff57de5000947b5ca81286b`
- 输入与来源见 `results/manifest.json`。
- 主结果见 `results/baseline_results.csv`；切分、逐校准 SN 与逐巡天结果见三个 robustness CSV。
- 运行：`python experiments/hubble_tension/analyze_hubble_tension.py`
- 测试：`python -m unittest experiments/hubble_tension/test_hubble_tension.py`

## 解释边界

这里的“无法解释”精确限定为：**base flat $\Lambda$CDM 无法在所引官方误差模型内同时拟合
Planck CMB 与本地距离梯。** 它不是“所有可能宇宙学模型均被排除”，也不是新发现；它是对
一个长期未解决异常的本地、可复现确认。

## 主要来源

- Pantheon+ cosmology analysis: https://arxiv.org/abs/2202.04077
- SH0ES 2022 distance ladder: https://arxiv.org/abs/2112.04510
- Official Pantheon+/SH0ES DataRelease: https://github.com/PantheonPlusSH0ES/DataRelease
- Planck 2018 cosmological parameters: https://arxiv.org/abs/1807.06209
- ACT DR6 power spectra and $\Lambda$CDM parameters: https://arxiv.org/abs/2503.14452
- ACT DR6 extended-model constraints: https://arxiv.org/abs/2503.14454
- JWST/HST distance-ladder cross-check: https://arxiv.org/abs/2408.11770
