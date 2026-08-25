# FLAMINGO / SWIFT 第一阶段报告

日期：2026-08-18 UTC  
项目目录：`/data1/gushengda/cosweb`  
目标论文：Schaye et al., *MNRAS* 526 (2023) 4978–5020，DOI `10.1093/mnras/stad2419`，arXiv `2306.04024`

## 结论摘要

- SWIFT checkout 严格等于指定的 Flamingo release：`c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`（tag `v2026.04`，提交日期 2026-04-24，subject `Flamingo release`）。工作树无已跟踪修改；子模块 `csds` 未初始化。
- **本阶段未成功构建 SWIFT**。官方开发仓库不含预生成的 `configure`，`autogen.sh` 在第一步以 `autoreconf: not found`、exit 127 停止。
- 已确认缺少 Autoconf、Automake、Libtool、MPI、FFTW、GSL、METIS、libconfig、HEALPix C API；Lightcone 构建还需要 CFITSIO。现有 HDF5 1.12.1 是 Conda 串行版，能用于串行构建，但不支持多节点并行 HDF5。
- 三个官方 100 Mpc example 中，L1_m10 质量分辨率最低、粒子数和资源需求最低，因此选作首个候选；但未经缩减的官方 100 Mpc L1_m10 仍不是适合单机直接跑到 z=0 的 smoke case。
- 没有下载任何 IC 或物理表格，也没有启动 L1 模拟。

## 输入材料与固定版本

已读取：

- `AGENTS.md`
- `Schaye_et_al_2023_FLAMINGO.pdf` 已确认存在且为 16,789,294 字节；本机没有可用 PDF 文本提取程序，无法直接抽取本地 PDF 正文，因此内容阅读与表格数值改用同一 DOI 对应的 Oxford Academic 官方 HTML 全文完成
- `repositories/SWIFT/examples/FLAMINGO/README`
- `L1_m8`、`L1_m9`、`L1_m10` 的 `flamingo.yml`、`getIC.sh`、`run.sh`
- 四个共享表格下载脚本

版本命令与结果：

```bash
git -C repositories/SWIFT rev-parse HEAD
# c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3

git -C repositories/SWIFT show -s --format='commit=%H%ncommit_date=%cI%nauthor=%an%nsubject=%s' HEAD
# commit_date=2026-04-24T18:07:39+02:00
# author=Matthieu Schaller
# subject=Flamingo release

git -C repositories/SWIFT tag --contains HEAD
# v2026.04
```

## g53 资源与依赖

| 项目 | 实测状态 |
|---|---|
| CPU | 4 × Intel Xeon Platinum 8280，112 物理核 / 224 线程，4 NUMA 节点 |
| 内存 | 503 GiB，总可用约 490 GiB；Swap 8 GiB 未用 |
| GPU | `nvidia-smi` 存在但无法连接驱动，不可用 |
| 磁盘 | 项目盘 14 TiB，总可用约 11 TiB，使用率 23% |
| GCC/G++ | Ubuntu GCC 11.4.0 |
| Make | `/usr/bin/make` |
| MPI | `mpicc`、`mpirun` 均不存在 |
| HDF5 | 1.12.1，`/data1/gushengda/anaconda3/bin/h5cc`；Parallel HDF5=no，threadsafe=yes |
| FFTW | 未发现命令、库或 pkg-config 条目 |
| GSL | 未发现 `gsl-config`、库或 pkg-config 条目 |
| METIS/ParMETIS | 未发现 |
| libconfig | 未发现；SWIFT 的 YAML parser 并不以它作为核心必需依赖，但按检查项记录为缺失 |
| HEALPix | `chealpix` / `healpix_cxx` 均未发现；`--enable-lightcone` 明确要求 HEALPix C API |
| CFITSIO | `pkg-config` 确认未发现；Lightcone 的 HEALPix 检查会同时链接 CFITSIO |
| Autotools | `autoreconf`、Autoconf、Automake、Libtool 不存在，构建首先被此项阻断 |

主要检测命令：

```bash
lscpu
free -h
nvidia-smi
df -h /data1/gushengda/cosweb
command -v mpicc mpirun gcc g++ h5cc h5pcc fftw-wisdom gsl-config metis mpmetis
h5cc -showconfig
pkg-config --modversion hdf5 hdf5-openmpi fftw3 gsl metis libconfig healpix_cxx chealpix cfitsio
conda list
```

## L1_m8、L1_m9、L1_m10 对比

论文表 1 的 L1 是 1 cGpc 全体积运行；仓库 README 说明下载脚本提供的是同质量分辨率的 100 Mpc 小盒，体积小 1000 倍。

| 模型 | 全 L1 初始粒子数（气体 + CDM + 中微子） | 初始气体质量 | CDM 质量 | 软化（comoving / proper） | 相对资源 |
|---|---:|---:|---:|---:|---|
| L1_m8 | `2×3600³ + 2000³` ≈ 101.3B | 1.34×10⁸ M☉ | 7.06×10⁸ M☉ | 11.2 ckpc / 2.85 pkpc | 最高 |
| L1_m9 | `2×1800³ + 1000³` ≈ 12.664B | 1.07×10⁹ M☉ | 5.65×10⁹ M☉ | 22.3 ckpc / 5.70 pkpc | 约 m8 的 1/8 粒子数 |
| L1_m10 | `2×900³ + 500³` ≈ 1.583B | 8.56×10⁹ M☉ | 4.52×10¹⁰ M☉ | 44.6 ckpc / 11.40 pkpc | 约 m9 的 1/8、m8 的 1/64 |

相同 100 Mpc example 按体积比例对应约：m8 `2×360³+200³` ≈ 101.3M、m9 `2×180³+100³` ≈ 12.664M、m10 `2×90³+50³` ≈ 1.583M 个初始粒子。实际 HDF5 header 尚未读取，因此这是由论文 L1 粒子数和 README 的 100 Mpc 说明推导的数量，不冒充文件实测值。

三个 `run.sh` 的运行选项相同：

```bash
../../../swift --flamingo -t 16 flamingo.yml --cosmology --power --lightcone -v 1
```

它们都先下载各自 IC 与四套共享物理表。YAML 主要差异随分辨率缩放，包括软化长度、粒子分裂质量阈值、BH seed halo mass、气体 nibbling 下限和反馈校准参数。L1_m10 还显式设置 `SNII_energy_erg: 0.0e51`。发现一个需保留而不擅自修正的官方不一致：`L1_m8/getIC.sh` 下载 m8 IC，但 `L1_m8/flamingo.yml` 的 `InitialConditions.file_name` 写的是 `FLAMINGO_m9_ICs.hdf5`。

## 下载对象与大小查询

官方脚本引用：

1. `FLAMINGO_m8_ICs.hdf5`
2. `FLAMINGO_m9_ICs.hdf5`
3. `FLAMINGO_m10_ICs.hdf5`
4. `yieldtables.tar.gz`
5. `X_Ray_tables_flamingo.hdf5`
6. `UV_dust1_CR1_G1_shield1.hdf5`
7. `photometry.tar.gz`

只执行了 `curl -sSIL --max-time 20 URL`，未请求或保存文件正文。g53 配置的 `127.0.0.1:17897` 反向代理当前未监听；批准后的无代理请求又因 DNS/外网不可达超时。因此服务器没有返回 `Content-Length`，**本阶段无法诚实给出 L1_m10 的实际下载字节数或四表合计大小**。这不是零字节，也不是已验证小于 10 GB；在恢复 SSH 反向代理前不得运行 `getIC.sh`。Oxford/FLAMINGO 网页检索得到的是发布数据与功率谱大小，不是这些 example IC，不能拿来替代。

代理恢复后只查询大小的准确命令：

```bash
cd /data1/gushengda/cosweb
for u in \
  https://virgodb.cosma.dur.ac.uk/swift-webstorage/ICs/FLAMINGO/FLAMINGO_m10_ICs.hdf5 \
  http://virgodb.cosma.dur.ac.uk/swift-webstorage/YieldTables/EAGLE/yieldtables.tar.gz \
  http://virgodb.cosma.dur.ac.uk/swift-webstorage/CoolingTables/COLIBRE/X_Ray_tables_flamingo.hdf5 \
  http://virgodb.cosma.dur.ac.uk/swift-webstorage/CoolingTables/COLIBRE/UV_dust1_CR1_G1_shield1.hdf5 \
  http://virgodb.cosma.dur.ac.uk/swift-webstorage/YieldTables/EAGLE/photometry.tar.gz
do
  curl -sSIL --max-time 30 "$u" | grep -Ei 'HTTP/|content-length:|content-range:|location:'
done
```

只有确认总量且任何单次计划不超过 10 GB 后，才可进入下载审批。

## 构建尝试

指定构建目录已创建：`/data1/gushengda/cosweb/build/flamingo`。

实际命令：

```bash
mkdir -p build/flamingo
/usr/bin/time -v repositories/SWIFT/autogen.sh
```

实际结果：

```text
repositories/SWIFT/autogen.sh: 6: autoreconf: not found
exit status: 127
maximum RSS: 1736 KiB
elapsed: 0.00 s
```

由于没有生成 `configure`，以下官方核心配置尚未执行，SWIFT 二进制也未产生：

```text
--with-subgrid=FLAMINGO
--with-hydro=sphenix
--with-kernel=wendland-C2
--enable-lightcone
```

构建未成功，因此按条件没有运行上游测试。

## 用户级依赖方案

不使用 sudo、不修改系统环境。建议下一阶段经用户批准后创建独立 Conda prefix：

```bash
conda create -p /data1/gushengda/cosweb/envs/flamingo-build -c conda-forge \
  autoconf automake libtool pkg-config make \
  gcc_linux-64 gxx_linux-64 openmpi 'hdf5=*=mpi_openmpi' \
  fftw gsl metis cfitsio healpix_cxx libconfig
```

预计环境下载与展开占用约 1–3 GiB；实际解算结果需用 `conda create --dry-run` 确认。METIS 和 libconfig 对单机最小 build 不是硬性核心依赖，但保留它们可覆盖用户要求的依赖状态及后续 MPI 负载划分；若求最小环境可先移除这两项。不得把现有串行 HDF5 与新 OpenMPI 混用。

## 下一阶段可复制命令

依赖安装获批并成功后：

```bash
cd /data1/gushengda/cosweb
export FLAMINGO_PREFIX=/data1/gushengda/cosweb/envs/flamingo-build
export PATH="$FLAMINGO_PREFIX/bin:$PATH"
export PKG_CONFIG_PATH="$FLAMINGO_PREFIX/lib/pkgconfig"

test "$(git -C repositories/SWIFT rev-parse HEAD)" = \
  c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3

cd repositories/SWIFT
./autogen.sh

cd /data1/gushengda/cosweb/build/flamingo
../../repositories/SWIFT/configure \
  --with-subgrid=FLAMINGO \
  --with-hydro=sphenix \
  --with-kernel=wendland-C2 \
  --enable-lightcone \
  --enable-mpi \
  --with-hdf5="$FLAMINGO_PREFIX/bin/h5pcc" \
  --with-fftw="$FLAMINGO_PREFIX" \
  --with-gsl="$FLAMINGO_PREFIX" \
  --with-metis="$FLAMINGO_PREFIX" \
  --with-cfitsio="$FLAMINGO_PREFIX" \
  --with-chealpix="$FLAMINGO_PREFIX"

make -j8
```

构建成功后只执行三个上游小测试，并用 shell 限制 8 GiB 虚拟内存、30 分钟：

```bash
cd /data1/gushengda/cosweb/build/flamingo
ulimit -v 8388608
export OMP_NUM_THREADS=8
timeout 30m make -C tests check TESTS='testGreetings testParser.sh testPeriodicBC.sh'
```

## g53 首次运行方案

g53 **不能直接运行完整 L1_m10**：论文中的 L1_m10 是 1 cGpc、约 1.583 billion 个初始粒子；单节点内存、I/O 和墙钟时间都不符合首个验证实验。即使仓库下载的是体积缩小 1000 倍的 100 Mpc example，也应先取得真实 IC/表格大小并完成 SWIFT 上游测试后再评估。

首个科学运行应保持官方 L1_m10 的 FLAMINGO/SPHENIX/subgrid 语义，但生成更小官方兼容 IC，并最小修改这些参数：

- `InitialConditions.file_name`：改为缩小 IC 文件；
- IC 的 `BoxSize` 和每边粒子数：建议先做 25 Mpc、约 `2×23³ + 13³` 粒子的 smoke（由 100 Mpc m10 分辨率按边长缩放推导），通过后再考虑 50 Mpc；
- `Gravity.mesh_side_length`：从 128 按盒与粒子分辨率缩小到 32（25 Mpc）或 64（50 Mpc）；
- 关闭或削减两个 lightcone 输出段及 HEALPix `nside=16384`，因为官方 README 明确警告 100 Mpc 盒的周期复制会产生大量 lightcone 输出；编译时仍保留 `--enable-lightcone` 以复现软件路径；
- snapshots/statistics/restarts 输出频率和终止尺度因子：smoke 先只跨很短尺度因子区间并保留极少输出；
- 运行线程从官方脚本的 16 改为最多 8。

上述缩放参数是下一阶段提案，不在本阶段擅自生成 IC 或修改官方 YAML。
