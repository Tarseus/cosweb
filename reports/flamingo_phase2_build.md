# FLAMINGO / SWIFT 第二阶段构建记录

日期：2026-08-18（UTC）

## 结果

- SWIFT 源码固定在 Flamingo release commit `c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3`。
- 独立 Conda prefix：`/data1/gushengda/cosweb/envs/flamingo-build`。
- out-of-tree 构建目录：`/data1/gushengda/cosweb/build/flamingo`。
- `swift` 和 `swift_mpi` 构建成功。
- 实际执行的三个上游测试全部通过：`testGreetings`、`testParser.sh`、`testPeriodicBC.sh`（3 PASS，0 FAIL）。
- 构建和测试通过后，下载了官方 L1_m10 example 的五个输入；没有执行 `run.sh`，也没有启动模拟。

## 构建配置

```text
--with-subgrid=FLAMINGO
--with-hydro=sphenix
--with-kernel=wendland-C2
--enable-lightcone
--enable-mpi
--with-hdf5=/data1/gushengda/cosweb/envs/flamingo-build/bin/h5pcc
--with-fftw=/data1/gushengda/cosweb/envs/flamingo-build
--with-gsl=/data1/gushengda/cosweb/envs/flamingo-build
--with-metis=/data1/gushengda/cosweb/envs/flamingo-build
--with-cfitsio=/data1/gushengda/cosweb/envs/flamingo-build
--with-chealpix=/data1/gushengda/cosweb/envs/flamingo-build
```

配置摘要确认 MPI、parallel HDF5、METIS、FFTW、GSL、HEALPix C 和 lightcone 均启用。关键依赖版本为 GCC 16.1.0、OpenMPI 5.0.10、HDF5 1.14.6 `mpi_openmpi`、FFTW 3.3.11、GSL 2.8、METIS 5.2.1、CFITSIO 4.6.4、chealpix 3.83.0。

HDF5 2.2.0 的 wrapper 输出包含分号分隔的链接依赖，SWIFT 此 release 的构建宏会把它们传给 shell，导致链接失败。因此环境固定到 parallel HDF5 1.14.6。另补装 `zlib` 开发包以提供最终链接所需的 `libz.so`。

SWIFT 在本次 out-of-tree 构建中运行时横幅显示 `Revision: unknown`，因为生成版本字符串时 Git 命令在构建目录执行。源码提交已使用以下独立检查确认，实验记录以该结果为准：

```bash
git -C /data1/gushengda/cosweb/repositories/SWIFT rev-parse HEAD
# c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3
```

## 测试边界

测试命令设置了 8 GiB 虚拟内存上限、`OMP_NUM_THREADS=8` 和 30 分钟超时。Automake 的 `check` 目标先构建其测试程序集合，但 `TESTS` 变量使实际执行范围保持为三个测试；最终摘要为：

```text
TOTAL: 3
PASS:  3
FAIL:  0
ERROR: 0
```

## 官方 L1_m10 输入

目录：`/data1/gushengda/cosweb/repositories/SWIFT/examples/FLAMINGO/L1_m10`

| 文件 | 字节数 |
|---|---:|
| `FLAMINGO_m10_ICs.hdf5` | 134,026,840 |
| `yieldtables.tar.gz` | 13,543 |
| `X_Ray_tables_flamingo.hdf5` | 820,263,787 |
| `UV_dust1_CR1_G1_shield1.hdf5` | 1,062,079,156 |
| `photometry.tar.gz` | 199,163 |
| **合计** | **2,016,582,489（约 1.878 GiB）** |

两个压缩包已按官方脚本语义解包为 `yieldtables/` 和 `photometry/`。各下载文件大小与下载前取得的官方服务器 `Content-Length` 一致。
