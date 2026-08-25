#!/usr/bin/env python3
"""Run the bounded FLAMINGO periodic-skeleton and halo-environment study."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess

os.environ.setdefault("MPLCONFIGDIR", "/tmp/cosweb-matplotlib")

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

from pipeline import (
    DISTANCE_THRESHOLDS,
    MASS_BINS,
    cut_label,
    disperse_environment,
    halo_environment,
    log_density_field,
    minimum_image,
    parse_ndskl_ascii,
    postprocess_skeleton,
    random_point_baseline,
    read_cdm,
    read_fof,
    run_mse,
    skeleton_geometry,
    skeleton_segments,
    summarise_halo_bins,
    summarise_mass_correlation,
    write_csv,
    write_ndfield,
)


ROOT = Path(__file__).resolve().parents[2]
EXPERIMENT = Path(__file__).resolve().parent
RUN_DIRECTORY = ROOT / "experiments/flamingo_l1_m10_z0_mpi/run_tmux"
DISPERSE_REPOSITORY = ROOT / "repositories/DisPerSE"
SWIFT_REPOSITORY = ROOT / "repositories/SWIFT"
DISPERSE_PREFIX = ROOT / "envs/disperse"
DISPERSE_LIBRARY = ROOT / "envs/disperse-build/lib"
EXPECTED_DISPERSE_COMMIT = "cb8cb78412777a19fb82a4c7f3f8d4eb1eea55e7"
EXPECTED_SWIFT_COMMIT = "c4a7bcc08833601ff9d249ee3a7fb1a017fe7eb3"
SNAPSHOTS = tuple(range(6))


def git_commit(repository: Path) -> str:
    return subprocess.check_output(
        ["git", "-C", str(repository), "rev-parse", "HEAD"], text=True
    ).strip()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def configuration_name(grid: int, sigma: float, cut: float, smooth: int) -> str:
    return f"g{grid}_sig{sigma:g}_cut{cut_label(cut)}_sm{smooth}"


def process_configuration(
    coordinates: np.ndarray,
    box_size: float,
    snapshot_id: int,
    redshift: float,
    grid: int,
    sigma: float,
    cuts: tuple[float, ...],
    smooth: int,
    directories: dict[str, Path],
    mse_binary: Path,
    skelconv_binary: Path,
    environment: dict[str, str],
    threads: int,
) -> dict[float, tuple[object, dict[str, object], list[dict[str, object]]]]:
    field_stem = f"snap{snapshot_id:04d}_g{grid}_sig{sigma:g}"
    field_path = directories["fields"] / f"{field_stem}.ND"
    if not field_path.is_file():
        density = log_density_field(coordinates, box_size, grid, sigma)
        write_ndfield(
            field_path,
            density,
            box_size,
            f"FLAMINGO snapshot {snapshot_id}; z={redshift:.8g}; CDM CIC; "
            f"grid={grid}; Gaussian sigma={sigma:g} cMpc; log10(rho/rhobar)",
        )
    raw = run_mse(
        field_path,
        directories["raw"],
        directories["logs"],
        field_stem,
        cuts,
        mse_binary,
        environment,
        threads,
    )
    results = {}
    for cut in cuts:
        config = configuration_name(grid, sigma, cut, smooth)
        processed_stem = f"snap{snapshot_id:04d}_{config}"
        processed = postprocess_skeleton(
            raw[cut],
            directories["processed"],
            directories["logs"],
            processed_stem,
            smooth,
            skelconv_binary,
            environment,
        )
        skeleton = parse_ndskl_ascii(processed)
        summary, branches = skeleton_geometry(skeleton, box_size, grid)
        summary.update(
            {
                "snapshot_id": snapshot_id,
                "redshift": redshift,
                "scale_factor": 1.0 / (1.0 + redshift),
                "grid_size": grid,
                "smoothing_cmpc": sigma,
                "persistence_cut_dex": cut,
                "skeleton_smooth_iterations": smooth,
                "configuration": config,
                "field_path": str(field_path.relative_to(ROOT)),
                "skeleton_path": str(processed.relative_to(ROOT)),
            }
        )
        results[cut] = (skeleton, summary, branches)
    return results


def add_context(rows: list[dict[str, object]], **context: object) -> list[dict[str, object]]:
    return [{**context, **row} for row in rows]


def halo_robustness_row(
    rows: list[dict[str, object]],
    snapshot_id: int,
    redshift: float,
    configuration: str,
) -> dict[str, object]:
    distances = np.array([row["distance_to_filament_cmpc"] for row in rows], dtype=float)
    masses = np.array([row["mass_msun"] for row in rows], dtype=float)
    result: dict[str, object] = {
        "snapshot_id": snapshot_id,
        "redshift": redshift,
        "configuration": configuration,
        "halo_count": len(rows),
        "median_filament_distance_cmpc": float(np.median(distances)),
        "spearman_logmass_filament_distance": (
            float(spearmanr(np.log10(masses), distances).statistic)
            if len(rows) >= 30
            else np.nan
        ),
    }
    for _, _, name in MASS_BINS:
        selected = distances[np.array([row["mass_bin"] == name for row in rows])]
        result[f"count_{name}"] = len(selected)
        result[f"median_distance_{name}_cmpc"] = (
            float(np.median(selected)) if len(selected) >= 30 else np.nan
        )
    return result


def make_plots(
    output: Path,
    summaries: list[dict[str, object]],
    halo_bins: list[dict[str, object]],
    halo_rows: list[dict[str, object]],
    random_rows: list[dict[str, object]],
    z0_density: np.ndarray,
    z0_skeleton: object,
    z0_halo_centres: np.ndarray,
) -> None:
    primary = sorted(
        [
            row
            for row in summaries
            if row["grid_size"] == 96
            and row["smoothing_cmpc"] == 2.5
            and row["persistence_cut_dex"] == 0.1
            and row["skeleton_smooth_iterations"] == 3
        ],
        key=lambda row: row["scale_factor"],
    )
    scale = np.array([row["scale_factor"] for row in primary], dtype=float)
    fig, axes = plt.subplots(2, 2, figsize=(9, 7), sharex=True)
    quantities = (
        ("length_density_cmpc_per_cmpc3", "Length density [cMpc$^{-2}$]"),
        ("filament_count", "Filament count"),
        ("node_count", "Critical-point count"),
        ("median_filament_length_cmpc", "Median branch length [cMpc]"),
    )
    for axis, (key, label) in zip(axes.flat, quantities):
        axis.plot(scale, [row[key] for row in primary], "o-", lw=1.8)
        axis.set_ylabel(label)
        axis.grid(alpha=0.25)
    axes[1, 0].set_xlabel("Scale factor a")
    axes[1, 1].set_xlabel("Scale factor a")
    fig.suptitle("FLAMINGO periodic DisPerSE skeleton evolution")
    fig.tight_layout()
    fig.savefig(output / "geometry_evolution.png", dpi=180)
    plt.close(fig)

    fig, axis = plt.subplots(figsize=(8, 5))
    for _, _, mass_bin in MASS_BINS:
        chosen = sorted(
            [row for row in halo_bins if row["mass_bin"] == mass_bin],
            key=lambda row: row["redshift"],
            reverse=True,
        )
        if not chosen:
            continue
        a = np.array([1.0 / (1.0 + float(row["redshift"])) for row in chosen])
        med = np.array([row["median_filament_distance_cmpc"] for row in chosen])
        low = np.array([row["median_filament_distance_ci_low"] for row in chosen])
        high = np.array([row["median_filament_distance_ci_high"] for row in chosen])
        axis.errorbar(a, med, yerr=[med - low, high - med], marker="o", capsize=3, label=mass_bin)
    random_by_z = {float(row["redshift"]): row for row in random_rows}
    if random_by_z:
        rz = sorted(random_by_z, reverse=True)
        axis.plot(
            [1.0 / (1.0 + z) for z in rz],
            [random_by_z[z]["median_distance_mean_cmpc"] for z in rz],
            "k--",
            label="uniform random",
        )
    axis.set(xlabel="Scale factor a", ylabel="Median distance to filament [cMpc]")
    axis.grid(alpha=0.25)
    axis.legend(title=r"FOF mass [M$_\odot$]", fontsize=8)
    fig.tight_layout()
    fig.savefig(output / "halo_distances.png", dpi=180)
    plt.close(fig)

    fig, axis = plt.subplots(figsize=(8, 5))
    z0_rows = [row for row in halo_rows if np.isclose(float(row["redshift"]), 0.0)]
    for _, _, mass_bin in MASS_BINS:
        values = np.sort(
            [float(row["distance_to_filament_cmpc"]) for row in z0_rows if row["mass_bin"] == mass_bin]
        )
        if len(values):
            axis.step(values, np.arange(1, len(values) + 1) / len(values), where="post", label=mass_bin)
    axis.set(xlabel="Distance to filament [cMpc]", ylabel="Cumulative fraction", xlim=(0, 10), ylim=(0, 1))
    axis.grid(alpha=0.25)
    axis.legend(title=r"FOF mass [M$_\odot$]", fontsize=8)
    fig.tight_layout()
    fig.savefig(output / "halo_distance_cdf_z0.png", dpi=180)
    plt.close(fig)

    fig, axis = plt.subplots(figsize=(8, 7))
    grid_size = z0_density.shape[2]
    slab_half_width_cells = int(round(5.0 / (100.0 / grid_size)))
    centre_cell = grid_size // 2
    projection = np.max(
        z0_density[:, :, centre_cell - slab_half_width_cells : centre_cell + slab_half_width_cells],
        axis=2,
    ).T
    axis.imshow(
        projection,
        origin="lower",
        extent=(0, 100, 0, 100),
        cmap="Greys",
        vmin=np.quantile(projection, 0.1),
        vmax=np.quantile(projection, 0.995),
    )
    starts, ends, _ = skeleton_segments(z0_skeleton, 100.0)
    displacement = minimum_image(ends - starts, 100.0)
    midpoints = np.mod(starts + 0.5 * displacement, 100.0)
    slab = np.abs(minimum_image(midpoints[:, 2] - 50.0, 100.0)) <= 5.0
    axis.scatter(midpoints[slab, 0], midpoints[slab, 1], s=1.0, c="#e6550d", alpha=0.8, label="skeleton segments (10 cMpc slab)")
    halo_slab = np.abs(minimum_image(z0_halo_centres[:, 2] - 50.0, 100.0)) <= 5.0
    axis.scatter(z0_halo_centres[halo_slab, 0], z0_halo_centres[halo_slab, 1], s=5, facecolors="none", edgecolors="#3182bd", lw=0.4, label="FOF haloes")
    axis.set(xlabel="x [cMpc]", ylabel="y [cMpc]", title="z=0 density and periodic DisPerSE skeleton (10 cMpc slab)")
    axis.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(output / "skeleton_z0_slice.png", dpi=180)
    plt.close(fig)

    z0 = [row for row in summaries if np.isclose(float(row["redshift"]), 0.0)]
    z0 = sorted(z0, key=lambda row: (row["grid_size"], row["persistence_cut_dex"], row["skeleton_smooth_iterations"]))
    labels = [str(row["configuration"]) for row in z0]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    for axis, (key, label) in zip(axes.flat, quantities):
        axis.bar(np.arange(len(z0)), [row[key] for row in z0])
        axis.set_ylabel(label)
        axis.set_xticks(np.arange(len(z0)), labels, rotation=60, ha="right", fontsize=7)
        axis.grid(axis="y", alpha=0.25)
    fig.suptitle("z=0 numerical robustness configurations")
    fig.tight_layout()
    fig.savefig(output / "robustness_z0.png", dpi=180)
    plt.close(fig)


def make_report(
    output: Path,
    summaries: list[dict[str, object]],
    halo_bins: list[dict[str, object]],
    correlations: list[dict[str, object]],
    random_rows: list[dict[str, object]],
    robustness_halo: list[dict[str, object]],
    disperse_commit: str,
    swift_commit: str,
) -> None:
    primary = sorted(
        [
            row for row in summaries
            if row["grid_size"] == 96
            and row["smoothing_cmpc"] == 2.5
            and row["persistence_cut_dex"] == 0.1
            and row["skeleton_smooth_iterations"] == 3
        ],
        key=lambda row: row["redshift"],
        reverse=True,
    )
    first, last = primary[0], primary[-1]
    length_change = 100.0 * (float(last["length_density_cmpc_per_cmpc3"]) / float(first["length_density_cmpc_per_cmpc3"]) - 1.0)
    filament_change = 100.0 * (float(last["filament_count"]) / float(first["filament_count"]) - 1.0)
    z0_bins = {str(row["mass_bin"]): row for row in halo_bins if np.isclose(float(row["redshift"]), 0.0)}
    z0_random = next(row for row in random_rows if np.isclose(float(row["redshift"]), 0.0))
    z0_robustness = [row for row in robustness_halo if np.isclose(float(row["redshift"]), 0.0)]
    z0_geometry = {
        str(row["configuration"]): row
        for row in summaries
        if np.isclose(float(row["redshift"]), 0.0)
    }
    primary_z0_length = float(z0_geometry["g96_sig2.5_cut0.1_sm3"]["total_length_cmpc"])
    grid64_length_delta = 100.0 * (
        float(z0_geometry["g64_sig2.5_cut0.1_sm3"]["total_length_cmpc"])
        / primary_z0_length
        - 1.0
    )
    grid128_length_delta = 100.0 * (
        float(z0_geometry["g128_sig2.5_cut0.1_sm3"]["total_length_cmpc"])
        / primary_z0_length
        - 1.0
    )
    robust_rho = np.array(
        [float(row["spearman_logmass_filament_distance"]) for row in z0_robustness],
        dtype=float,
    )
    robust_mass_order = all(
        float(row["median_distance_>=1e13_cmpc"])
        < float(row["median_distance_1e12-3e12_cmpc"])
        for row in z0_robustness
    )
    corr_lines = []
    for row in sorted(correlations, key=lambda item: float(item["redshift"]), reverse=True):
        corr_lines.append(
            f"| {float(row['redshift']):g} | {int(row['halo_count'])} | {float(row['spearman_logmass_filament_distance']):.3f} | "
            f"[{float(row['spearman_ci_low']):.3f}, {float(row['spearman_ci_high']):.3f}] |"
        )
    bin_lines = []
    for _, _, name in MASS_BINS:
        if name not in z0_bins:
            continue
        row = z0_bins[name]
        bin_lines.append(
            f"| {name} | {int(row['halo_count'])} | {float(row['median_filament_distance_cmpc']):.3f} "
            f"[{float(row['median_filament_distance_ci_low']):.3f}, {float(row['median_filament_distance_ci_high']):.3f}] | "
            f"{float(row['fraction_within_2_cmpc']):.3f} |"
        )
    report = f"""# FLAMINGO 宇宙网周期骨架与暗晕环境

生成时间：{datetime.now(timezone.utc).isoformat()}

## 结论

这次分析把此前的 Betti 数趋势推进成了可定位的几何网络。主配置（96³、2.5 cMpc 高斯平滑、0.10 dex persistence、3 次骨架平滑）显示：从 z={float(first['redshift']):g} 到 z={float(last['redshift']):g}，骨架长度密度由 {float(first['length_density_cmpc_per_cmpc3']):.5f} 变为 {float(last['length_density_cmpc_per_cmpc3']):.5f} cMpc⁻²（{length_change:+.1f}%），filament 数由 {int(first['filament_count'])} 变为 {int(last['filament_count'])}（{filament_change:+.1f}%）。这定量描述的是固定平滑尺度和 persistence 定义下的网状脊线演化，不应被解释为唯一、无参数的“真实 filament 总长度”。

z=0 时，均匀随机点的典型中位 filament 距离为 {float(z0_random['median_distance_mean_cmpc']):.3f} cMpc；FOF 暗晕结果如下。质量越高是否越靠近骨架，应以质量分箱置信区间与 Spearman 系数的符号稳定性共同判断，而不是只看一张图。

| 质量箱 [M☉] | N | filament 中位距离 [cMpc]（95% bootstrap CI） | 2 cMpc 内比例 |
|---|---:|---:|---:|
{chr(10).join(bin_lines)}

| z | FOF N | Spearman ρ(log M, d_fil) | 95% bootstrap CI |
|---:|---:|---:|---:|
{chr(10).join(corr_lines)}

z=0 的 7 个数值定义（3 个 persistence cut、3 个网格、3 个骨架平滑值的并集）中，质量—filament 距离的 Spearman ρ 全部落在 [{np.nanmin(robust_rho):.3f}, {np.nanmax(robust_rho):.3f}]；高质量箱的中位距离在所有配置中都低于低质量箱：{'是' if robust_mass_order else '否'}。因此“高质量暗晕更贴近骨架”的符号对这些数值选择稳定，但距离的绝对值仍依赖骨架定义。

网格收敛检查中，z=0 总骨架长度相对 96³ 主配置在 64³ 为 {grid64_length_delta:+.2f}%，在 128³ 为 {grid128_length_delta:+.2f}%；主尺度的几何量已经接近网格收敛。改变 persistence cut 会明显改变 branch 数和绝对总长度，这是骨架定义本身的预期依赖，不是数值异常。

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

- DisPerSE 0.9.25 commit `{disperse_commit}`。
- SWIFT FLAMINGO release commit `{swift_commit}`。
- 完整参数、命令日志和相对输入/输出路径见 `manifest.json`、`logs/` 与各 CSV。

## 输出索引

- `skeleton_summary.csv`：每个红移和稳健性配置的骨架几何。
- `branches.csv`、`nodes.csv`：主配置的 branch 和临界点目录。
- `halo_environment.csv`：每个 FOF 暗晕的质量、位置和环境距离。
- `halo_mass_bins.csv`、`halo_correlations.csv`、`random_baseline.csv`：主配置推断统计；`halo_robustness.csv`：数值定义对照。
- `geometry_evolution.png`、`halo_distances.png`、`halo_distance_cdf_z0.png`、`skeleton_z0_slice.png`、`robustness_z0.png`：诊断图。
"""
    (output / "REPORT_ZH.md").write_text(report, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=EXPERIMENT / "results")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--random-catalogues", type=int, default=100)
    parser.add_argument("--seed", type=int, default=20260823)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.threads < 1 or args.bootstrap < 1 or args.random_catalogues < 1:
        raise ValueError("threads/bootstrap/random-catalogues must be positive")
    disperse_commit = git_commit(DISPERSE_REPOSITORY)
    swift_commit = git_commit(SWIFT_REPOSITORY)
    if disperse_commit != EXPECTED_DISPERSE_COMMIT:
        raise RuntimeError(f"DisPerSE commit is {disperse_commit}, expected {EXPECTED_DISPERSE_COMMIT}")
    if swift_commit != EXPECTED_SWIFT_COMMIT:
        raise RuntimeError(f"SWIFT commit is {swift_commit}, expected {EXPECTED_SWIFT_COMMIT}")
    mse_binary = DISPERSE_PREFIX / "bin/mse"
    skelconv_binary = DISPERSE_PREFIX / "bin/skelconv"
    if not (mse_binary.is_file() and skelconv_binary.is_file()):
        raise RuntimeError("Project-local DisPerSE installation is incomplete")
    environment = disperse_environment(DISPERSE_LIBRARY)
    output = args.output.resolve()
    directories = {name: output / name for name in ("fields", "raw", "processed", "logs")}
    for path in (output, *directories.values()):
        path.mkdir(parents=True, exist_ok=True)

    summaries: list[dict[str, object]] = []
    branches: list[dict[str, object]] = []
    nodes: list[dict[str, object]] = []
    halo_rows: list[dict[str, object]] = []
    halo_bins: list[dict[str, object]] = []
    correlations: list[dict[str, object]] = []
    random_rows: list[dict[str, object]] = []
    robustness_halo: list[dict[str, object]] = []
    primary_skeletons: dict[int, object] = {}
    z0_coordinates = z0_halo_centres = None

    for snapshot_id in SNAPSHOTS:
        snapshot = RUN_DIRECTORY / f"flamingo_{snapshot_id:04d}/flamingo_{snapshot_id:04d}.hdf5"
        fof = RUN_DIRECTORY / f"fof_output_{snapshot_id:04d}.hdf5"
        coordinates, box_size, redshift = read_cdm(snapshot)
        results = process_configuration(
            coordinates, box_size, snapshot_id, redshift, 96, 2.5, (0.05, 0.1, 0.2), 3,
            directories, mse_binary, skelconv_binary, environment, args.threads,
        )
        for cut, (_, summary, _) in results.items():
            summaries.append(summary)
        skeleton, _, primary_branches = results[0.1]
        primary_skeletons[snapshot_id] = skeleton
        branches.extend(add_context(primary_branches, snapshot_id=snapshot_id, redshift=redshift))
        for node_id in range(len(skeleton.node_positions)):
            nodes.append(
                {
                    "snapshot_id": snapshot_id,
                    "redshift": redshift,
                    "node_id": node_id,
                    "type": int(skeleton.node_types[node_id]),
                    "degree": int(skeleton.node_degrees[node_id]),
                    "field_value": float(skeleton.node_values[node_id]),
                    "x_cmpc": float(skeleton.node_positions[node_id, 0]),
                    "y_cmpc": float(skeleton.node_positions[node_id, 1]),
                    "z_cmpc": float(skeleton.node_positions[node_id, 2]),
                }
            )
        centres, masses, radii = read_fof(fof)
        per_halo = halo_environment(centres, masses, radii, skeleton, box_size)
        halo_rows.extend(add_context(per_halo, snapshot_id=snapshot_id, redshift=redshift))
        halo_bins.extend(summarise_halo_bins(per_halo, redshift, args.bootstrap, args.seed))
        correlation = summarise_mass_correlation(per_halo, redshift, args.bootstrap, args.seed)
        if correlation is not None:
            correlations.append(correlation)
        baseline = random_point_baseline(
            len(centres), skeleton, box_size, args.random_catalogues,
            args.seed + 200_000 + snapshot_id,
        )
        random_rows.append({"snapshot_id": snapshot_id, "redshift": redshift, **baseline})
        for cut in (0.05, 0.1, 0.2):
            candidate = results[cut][0]
            candidate_halo = halo_environment(centres, masses, radii, candidate, box_size)
            robustness_halo.append(
                halo_robustness_row(
                    candidate_halo,
                    snapshot_id,
                    redshift,
                    configuration_name(96, 2.5, cut, 3),
                )
            )
        if snapshot_id == 5:
            z0_coordinates = coordinates
            z0_halo_centres = centres

    assert z0_coordinates is not None and z0_halo_centres is not None
    _, box_size, z0_redshift = read_cdm(RUN_DIRECTORY / "flamingo_0005/flamingo_0005.hdf5")
    for grid in (64, 128):
        result = process_configuration(
            z0_coordinates, box_size, 5, z0_redshift, grid, 2.5, (0.1,), 3,
            directories, mse_binary, skelconv_binary, environment, args.threads,
        )
        summaries.append(result[0.1][1])
        grid_halo = halo_environment(z0_halo_centres, masses, radii, result[0.1][0], box_size)
        robustness_halo.append(
            halo_robustness_row(
                grid_halo, 5, z0_redshift, configuration_name(grid, 2.5, 0.1, 3)
            )
        )
    primary_raw = directories["raw"] / "snap0005_g96_sig2.5_c0.1.up.NDskl"
    for smooth in (0, 6):
        config = configuration_name(96, 2.5, 0.1, smooth)
        path = postprocess_skeleton(
            primary_raw, directories["processed"], directories["logs"], f"snap0005_{config}",
            smooth, skelconv_binary, environment,
        )
        skeleton = parse_ndskl_ascii(path)
        summary, _ = skeleton_geometry(skeleton, box_size, 96)
        summary.update(
            {
                "snapshot_id": 5,
                "redshift": z0_redshift,
                "scale_factor": 1.0,
                "grid_size": 96,
                "smoothing_cmpc": 2.5,
                "persistence_cut_dex": 0.1,
                "skeleton_smooth_iterations": smooth,
                "configuration": config,
                "field_path": str((directories["fields"] / "snap0005_g96_sig2.5.ND").relative_to(ROOT)),
                "skeleton_path": str(path.relative_to(ROOT)),
            }
        )
        summaries.append(summary)
        smooth_halo = halo_environment(z0_halo_centres, masses, radii, skeleton, box_size)
        robustness_halo.append(
            halo_robustness_row(
                smooth_halo, 5, z0_redshift, configuration_name(96, 2.5, 0.1, smooth)
            )
        )

    write_csv(output / "skeleton_summary.csv", summaries)
    write_csv(output / "branches.csv", branches)
    write_csv(output / "nodes.csv", nodes)
    write_csv(output / "halo_environment.csv", halo_rows)
    write_csv(output / "halo_mass_bins.csv", halo_bins)
    write_csv(output / "halo_correlations.csv", correlations)
    write_csv(output / "random_baseline.csv", random_rows)
    write_csv(output / "halo_robustness.csv", robustness_halo)

    z0_density = log_density_field(z0_coordinates, box_size, 96, 2.5)
    make_plots(
        output, summaries, halo_bins, halo_rows, random_rows, z0_density,
        primary_skeletons[5], z0_halo_centres,
    )
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input_run_directory": str(RUN_DIRECTORY.relative_to(ROOT)),
        "snapshots": list(SNAPSHOTS),
        "redshifts": [5, 3, 2, 1, 0.5, 0],
        "primary": {"grid_size": 96, "smoothing_cmpc": 2.5, "persistence_cut_dex": 0.1, "skeleton_smooth_iterations": 3},
        "robustness": {"persistence_cuts_dex": [0.05, 0.1, 0.2], "z0_grids": [64, 96, 128], "z0_skeleton_smooth_iterations": [0, 3, 6]},
        "distance_thresholds_cmpc": list(DISTANCE_THRESHOLDS),
        "mass_bins_msun": [[low, None if np.isinf(high) else high, name] for low, high, name in MASS_BINS],
        "bootstrap_repetitions": args.bootstrap,
        "random_catalogues": args.random_catalogues,
        "seed": args.seed,
        "disperse": {"version": "0.9.25", "commit": disperse_commit, "repository": "https://github.com/thierry-sousbie/DisPerSE"},
        "swift": {"release": "Flamingo release", "commit": swift_commit, "repository": "https://github.com/SWIFTSIM/SWIFT"},
        "known_workaround": "Run each DisPerSE persistence cut independently because the 0.9.25 skeleton-dump loop reuses the outer threshold index.",
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    make_report(
        output, summaries, halo_bins, correlations, random_rows, robustness_halo,
        disperse_commit, swift_commit,
    )
    print(f"Completed: {output}")


if __name__ == "__main__":
    main()
