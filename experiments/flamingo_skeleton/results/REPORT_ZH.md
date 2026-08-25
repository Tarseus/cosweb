# FLAMINGO 宇宙网周期骨架与暗晕环境

生成时间：2026-08-23T05:13:58.485971+00:00

## 结论

这次分析把此前的 Betti 数趋势推进成了可定位的几何网络。主配置（96³、2.5 cMpc 高斯平滑、0.10 dex persistence、3 次骨架平滑）显示：从 z=5 到 z=0，骨架长度密度由 0.00406 变为 0.00739 cMpc⁻²（+81.9%），filament 数由 306 变为 760（+148.4%）。这定量描述的是固定平滑尺度和 persistence 定义下的网状脊线演化，不应被解释为唯一、无参数的“真实 filament 总长度”。

z=0 时，均匀随机点的典型中位 filament 距离为 5.893 cMpc；FOF 暗晕结果如下。质量越高是否越靠近骨架，应以质量分箱置信区间与 Spearman 系数的符号稳定性共同判断，而不是只看一张图。

| 质量箱 [M☉] | N | filament 中位距离 [cMpc]（95% bootstrap CI） | 2 cMpc 内比例 |
|---|---:|---:|---:|
| 1e12-3e12 | 571 | 1.716 [1.502, 1.950] | 0.559 |
| 3e12-1e13 | 451 | 1.095 [0.972, 1.253] | 0.678 |
| >=1e13 | 251 | 0.500 [0.444, 0.574] | 0.916 |

| z | FOF N | Spearman ρ(log M, d_fil) | 95% bootstrap CI |
|---:|---:|---:|---:|
| 3 | 257 | -0.306 | [-0.407, -0.190] |
| 2 | 629 | -0.236 | [-0.312, -0.158] |
| 1 | 1108 | -0.312 | [-0.367, -0.255] |
| 0.5 | 1265 | -0.376 | [-0.424, -0.329] |
| 0 | 1273 | -0.374 | [-0.422, -0.323] |

z=0 的 7 个数值定义（3 个 persistence cut、3 个网格、3 个骨架平滑值的并集）中，质量—filament 距离的 Spearman ρ 全部落在 [-0.384, -0.354]；高质量箱的中位距离在所有配置中都低于低质量箱：是。因此“高质量暗晕更贴近骨架”的符号对这些数值选择稳定，但距离的绝对值仍依赖骨架定义。

网格收敛检查中，z=0 总骨架长度相对 96³ 主配置在 64³ 为 -2.42%，在 128³ 为 +0.31%；主尺度的几何量已经接近网格收敛。改变 persistence cut 会明显改变 branch 数和绝对总长度，这是骨架定义本身的预期依赖，不是数值异常。

## 方法与限定

- 输入为已经验证过的 100 cMpc FLAMINGO L1_m10 缩小模拟的六个快照（z=5、3、2、1、0.5、0）及其 FOF 目录；没有重新运行或扩大模拟。
- CDM 粒子用周期 CIC 沉积，转成 log10(ρ/ρ̄)，再作 2.5 cMpc 周期高斯平滑。
- DisPerSE 使用 `-periodicity 111 -upSkl -forceLoops`；主 persistence cut 为 0.10 dex，另以 0.05/0.20 dex、64³/128³ 网格和 0/6 次骨架平滑作 z=0 稳健性检查。
- 暗晕到 filament 的距离是三维周期边界下到折线段的精确最短距离；到 node 的距离同样使用周期度量。
- 质量箱少于 30 个暗晕时不作分箱推断。bootstrap 仅量化有限样本不确定度，没有包含宇宙方差；这里只有一个 100 cMpc 盒子。
- persistence、密度平滑和网格分辨率都会改变骨架复杂度，因此绝对计数只在同一算法定义内比较。
- 骨架和 FOF 暗晕来自同一个 CDM 密度场，所以质量—距离关系是模拟内部结构的一致性结果，不是独立观测检验，也不能单独建立因果关系。跨红移质量箱包含不同暗晕群体；未接 merger tree 前不能把中位距离变化解释成单个暗晕的迁移轨迹。
- 均匀随机目录只提供几何占据率基线，不控制物质本身的聚集性。
- DisPerSE 0.9.25 的多阈值骨架导出存在循环索引缺陷；本管线对每个 cut 独立调用 `mse`，并用原子化 staging 避免中断文件被当作有效缓存。

## 可复现版本

- DisPerSE 0.9.25 commit `cb8cb78412777a19fb82a4c7f3f8d4eb1eea55e7`。
- SWIFT FLAMINGO release commit `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`。
- 完整参数、命令日志和相对输入/输出路径见 `manifest.json`、`logs/` 与各 CSV。

## 输出索引

- `skeleton_summary.csv`：每个红移和稳健性配置的骨架几何。
- `branches.csv`、`nodes.csv`：主配置的 branch 和临界点目录。
- `halo_environment.csv`：每个 FOF 暗晕的质量、位置和环境距离。
- `halo_mass_bins.csv`、`halo_correlations.csv`、`random_baseline.csv`：主配置推断统计；`halo_robustness.csv`：数值定义对照。
- `geometry_evolution.png`、`halo_distances.png`、`halo_distance_cdf_z0.png`、`skeleton_z0_slice.png`、`robustness_z0.png`：诊断图。
