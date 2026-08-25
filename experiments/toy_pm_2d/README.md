# 二维周期 particle-mesh 自引力 toy model

这是一个教学性质的 toy model，用来隔离演示“严格均匀初态是对称解，而微小扰动可在自引力下增长”。它不是对 Millennium Simulation 或任何现有论文的完整复现，也不包含三维宇宙学膨胀、暗物质真实初始功率谱、单位制转换、软化标定或生产级积分器。

## 模型

在边长为 1 的二维周期正方形中，采用无量纲方程

\[
\nabla^2\phi=\delta=\rho/\bar\rho-1,\qquad
\ddot{\boldsymbol x}=-\nabla\phi.
\]

粒子质量用 cloud-in-cell（CIC）沉积到网格；Poisson 方程和网格梯度用 FFT 求解；力再由 CIC 插值回粒子；位置和速度用 kick-drift-kick leapfrog 更新，位置每步对 1 取模实现周期边界。这里的二维 Poisson 引力和静态背景只是定性模型。

两组实验共享粒子数、网格、步长、步数、积分器和零初速度：

- A（uniform）：每个网格单元中心放一个粒子，不加扰动。CIC 密度严格为常数，去除 Poisson 零模后力为零。
- B（perturbed）：从固定种子高斯随机场构造无旋位移场，满足 `div(s)=-delta`，位移 RMS 为 0.05 个网格单元。它近似生成一个很小的高斯密度扰动。

## 运行

从本目录执行：

```bash
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
export MPLCONFIGDIR=/data1/gushengda/cosweb/.mplconfig
python3 -m pytest -q
/usr/bin/time -v python3 toy_pm.py --n 32 --steps 20 --dt 0.05 --out outputs/smoke
/usr/bin/time -v python3 toy_pm.py --n 128 --steps 160 --dt 0.05 --seed 20210818 --amplitude 0.05 --out outputs/formal
```

输出包括 `density_comparison.png`、`density_contrast.png`、`power_spectrum.png`，两组的 CSV 指标和压缩状态 NPZ，以及汇总 `summary.json`。CSV 中的聚集指标是密度对比度 RMS 和最大绝对值。

## 验证与实际结果

最小测试检查：(1) 均匀晶格在演化中保持均匀且网格质量和等于粒子数；(2) 跨周期平移不改变 CIC 密度；(3) 相同随机种子逐位复现初态和终态。2026-08-18 实际执行为 2 项测试全部通过。

smoke 使用 `n=32, steps=20, dt=0.05`：墙钟 1.77 秒，峰值 RSS 115,968 KiB；均匀组 RMS 从 0 保持为 0，扰动组从 0.04894 增至 0.06666。

正式实验使用 `n=128, steps=160, dt=0.05, seed=20210818, amplitude=0.05`：墙钟 4.85 秒，峰值 RSS 117,156 KiB；均匀组 RMS 从 0 保持为 0，扰动组从 0.03857 增至 3.38854。两组初末 CIC 网格总质量均为 16,384（扰动初态只有约 `4e-12` 的浮点舍入差），终态粒子坐标均在 `[0,1)`。这支持本 toy model 的目标结论：完全均匀的离散对称态不会无因产生结构，而显式微扰在自引力下增长并形成聚集。详细逐步指标见 `outputs/*/*_metrics.csv`。
