# Axion-EDE cosmic-web topology

本目录包含一项已经完成的、预注册、同相位三模型 N-body 研究：检验
axion-EDE 宇宙网是否含有超越一维密度分布和实测功率谱的拓扑信息。

## 已锁定结论

在 16 对 300 Mpc、128^3 粒子的 SWIFT 模拟中，EDE 相对基准 LCDM 的
功率谱条件化 H1 拓扑残差在 z=1 为正：配对均值 0.0037145，16 对中 15
对为正，精确双侧 p=0.0001221。平滑尺度 4/6 Mpc、z=0.5、96^3/160^3
网格的五项预注册方向检验全部通过。

机制对照给出更重要的解释：EDE 与具有相同标准参数但没有早期标量场的
shifted-LCDM 之间，R1 在 z=1 和 z=0 都不显著（BH q=0.3269）；而
shifted-LCDM 与基准 LCDM 的差异显著。因此当前结果不是“检测到 EDE
独特印记”，而是“两个已发表最佳拟合模型可以被该拓扑量区分，但差异主要
来自伴随的标准宇宙学参数平移”。

EDENS 外部验证未执行：OpenCosmo 目前要求 NERSC/ALCF/DOE 资格账号，且
没有匿名 EDENS 下载端点。详情见 `EXTERNAL_VALIDATION.md`。

## 规模与质量控制

- 48/48 个科学 N-body 运行、144/144 个快照通过输出验证；
- 256 个拓扑场和 4096 个相位代理通过全量验证；
- 所有场恢复三维环面本质 Betti 向量 [1,3,3,1]；
- 没有按科学值排除任何种子；
- SWIFT 固定在 Flamingo release
  `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`。

## 关键文件

- `PREREGISTRATION.md`：冻结设计、门槛、修订与偏离；
- `MANUSCRIPT_DRAFT.md`：英文论文初稿；
- `RESULTS.zh-CN.md`：中文结果和宣称边界；
- `REPRODUCIBILITY.md`：验证 retained 结果和全流程复现顺序；
- `runs/primary/`：不可覆盖的主检验与稳健性结果；
- `runs/secondary/`：BH 校正后的机制检验族；
- `runs/reporting/`：CSV、图、语义摘要与 SHA-256 证据清单；
- `scripts/validate_all_topology_outputs.py`：全量拓扑完整性验证器。

32^3 smoke 数值不进入任何科学效应或显著性结论。
