# g53 资源盘点

检测时间：2026-08-18（UTC）。检测均为只读命令。

## 硬件与系统

- 系统：Ubuntu 22.04，Linux 5.15.0-179-generic，x86_64
- CPU：4 × Intel Xeon Platinum 8280（每路 28 核、每核 2 线程），共 112 物理核 / 224 逻辑 CPU，4 个 NUMA 节点
- 内存：503 GiB 总量，约 490 GiB 可用；Swap 8 GiB，未使用
- GPU：`nvidia-smi` 存在，但无法连接 NVIDIA 驱动，因此本实验不使用 GPU
- 项目磁盘：`/dev/sdb1`，14 TiB 总量，3.1 TiB 已用，约 11 TiB 可用（23% 使用率）
- 进程限制：打开文件数 1024；未发现会约束本实验的 CPU 时间或虚拟内存上限

## Python 与科学计算库

- Python 3.12.7：`/data1/gushengda/anaconda3/bin/python3`
- NumPy 1.26.4
- SciPy 1.13.1
- Matplotlib 3.9.2
- pytest 7.4.4
- Numba 0.60.0
- h5py 3.11.0

现有环境已满足 toy PM 实验，无需安装依赖或创建 `.venv`。运行时设置 `OMP_NUM_THREADS=8`、`OPENBLAS_NUM_THREADS=8`、`MKL_NUM_THREADS=8`，并把 Matplotlib 缓存放在项目目录。

## 规模判断

建议的 128×128 正式实验仅含 16,384 个粒子和 128×128 网格。主要数组的理论数据量不足 10 MiB；即使计入 Python、绘图和 FFT 工作区，预计峰值常驻内存远低于 4 GiB。CPU 和磁盘均有充足余量。先运行 32×32 smoke test，再运行 128×128 正式实验。

## 检测命令

```bash
uname -a
lscpu
free -h
nvidia-smi
df -h /data1/gushengda/cosweb
python3 --version
python3 -c 'import numpy, scipy, matplotlib, pytest, numba, h5py'
ulimit -a
```
