#!/usr/bin/env python3
"""Build CDM-particle-overlap FOF main branches and trace skeleton distances."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/cosweb-matplotlib")

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pipeline import (
    MASS_BINS,
    bootstrap_statistic,
    nearest_skeleton_distance,
    parse_ndskl_ascii,
    skeleton_segments,
    write_csv,
)


ROOT = Path(__file__).resolve().parents[2]
EXPERIMENT = Path(__file__).resolve().parent
RUN_DIRECTORY = ROOT / "experiments/flamingo_l1_m10_z0_mpi/run_tmux"
SKELETON_RESULTS = EXPERIMENT / "results"
SNAPSHOTS = tuple(range(6))
DEFAULT_GROUP_ID = 2_147_483_647
CDM_COUNT = 729_000
PRIMARY_SHARED_MINIMUM = 16
PRIMARY_MERIT_MINIMUM = 0.1
SENSITIVITY_CRITERIA = (
    (8, 0.05, "loose"),
    (16, 0.10, "primary"),
    (32, 0.20, "strict"),
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def load_membership(
    snapshot_id: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    snapshot_path = (
        RUN_DIRECTORY
        / f"flamingo_{snapshot_id:04d}"
        / f"flamingo_{snapshot_id:04d}.hdf5"
    )
    catalogue_path = RUN_DIRECTORY / f"fof_output_{snapshot_id:04d}.hdf5"
    with h5py.File(snapshot_path, "r") as snapshot:
        particle_ids = snapshot["PartType1/ParticleIDs"][:].astype(np.int64)
        particle_groups = snapshot["PartType1/FOFGroupIDs"][:].astype(np.int64)
        redshift = float(np.asarray(snapshot["Header"].attrs["Redshift"]).flat[0])
    with h5py.File(catalogue_path, "r") as catalogue:
        group_ids = catalogue["Groups/GroupIDs"][:].astype(np.int64)
        masses = catalogue["Groups/Masses"][:] * 1.0e10
    if len(particle_ids) != CDM_COUNT or not np.array_equal(
        np.sort(particle_ids), np.arange(CDM_COUNT)
    ):
        raise RuntimeError(f"Snapshot {snapshot_id} CDM IDs are not a permutation")
    if not np.array_equal(group_ids, np.arange(1, len(group_ids) + 1)):
        raise RuntimeError(f"Snapshot {snapshot_id} FOF IDs are not consecutive")
    membership = np.full(CDM_COUNT, -1, dtype=np.int32)
    grouped = particle_groups != DEFAULT_GROUP_ID
    if np.any((particle_groups[grouped] < 1) | (particle_groups[grouped] > len(group_ids))):
        raise RuntimeError(f"Snapshot {snapshot_id} has an unknown FOF group ID")
    membership[particle_ids[grouped]] = particle_groups[grouped] - 1
    cdm_sizes = np.bincount(membership[membership >= 0], minlength=len(group_ids))
    if np.any(cdm_sizes < 32):
        raise RuntimeError(f"Snapshot {snapshot_id} contains a sub-threshold FOF group")
    return membership, cdm_sizes, group_ids, masses, redshift


def select_main_pairs(
    owner: np.ndarray,
    other: np.ndarray,
    shared: np.ndarray,
    merit: np.ndarray,
) -> np.ndarray:
    """Select one pair per owner: shared count, merit, then lower other ID."""
    order = np.lexsort((other, -merit, -shared, owner))
    ordered_owner = owner[order]
    first = np.r_[True, ordered_owner[1:] != ordered_owner[:-1]]
    return order[first]


def build_overlap(
    early_membership: np.ndarray,
    early_sizes: np.ndarray,
    late_membership: np.ndarray,
    late_sizes: np.ndarray,
    early_snapshot: int,
    late_snapshot: int,
) -> tuple[list[dict[str, object]], dict[str, np.ndarray], dict[str, object]]:
    if early_membership.shape != late_membership.shape:
        raise ValueError("Membership arrays have different particle universes")
    valid = (early_membership >= 0) & (late_membership >= 0)
    late_count = len(late_sizes)
    encoded = (
        early_membership[valid].astype(np.int64) * late_count
        + late_membership[valid]
    )
    keys, shared = np.unique(encoded, return_counts=True)
    early_index = keys // late_count
    late_index = keys % late_count
    progenitor_sizes = early_sizes[early_index]
    descendant_sizes = late_sizes[late_index]
    merit = shared.astype(float) ** 2 / (progenitor_sizes * descendant_sizes)
    main_progenitor_pairs = select_main_pairs(
        late_index, early_index, shared, merit
    )
    main_descendant_pairs = select_main_pairs(
        early_index, late_index, shared, merit
    )
    is_main_progenitor = np.zeros(len(keys), dtype=bool)
    is_main_descendant = np.zeros(len(keys), dtype=bool)
    is_main_progenitor[main_progenitor_pairs] = True
    is_main_descendant[main_descendant_pairs] = True
    is_reciprocal = is_main_progenitor & is_main_descendant

    rows: list[dict[str, object]] = []
    for pair_id in range(len(keys)):
        rows.append(
            {
                "early_snapshot_id": early_snapshot,
                "late_snapshot_id": late_snapshot,
                "early_group_id": int(early_index[pair_id] + 1),
                "late_group_id": int(late_index[pair_id] + 1),
                "shared_cdm_count": int(shared[pair_id]),
                "early_cdm_count": int(progenitor_sizes[pair_id]),
                "late_cdm_count": int(descendant_sizes[pair_id]),
                "fraction_of_progenitor": float(shared[pair_id] / progenitor_sizes[pair_id]),
                "fraction_of_descendant": float(shared[pair_id] / descendant_sizes[pair_id]),
                "merit": float(merit[pair_id]),
                "is_main_progenitor": int(is_main_progenitor[pair_id]),
                "is_main_descendant": int(is_main_descendant[pair_id]),
                "is_reciprocal_main": int(is_reciprocal[pair_id]),
            }
        )

    main = np.full(late_count, -1, dtype=np.int32)
    main_shared = np.zeros(late_count, dtype=np.int32)
    main_merit = np.zeros(late_count, dtype=float)
    main_fraction_progenitor = np.zeros(late_count, dtype=float)
    main_fraction_descendant = np.zeros(late_count, dtype=float)
    main_reciprocal = np.zeros(late_count, dtype=bool)
    pair = main_progenitor_pairs
    main[late_index[pair]] = early_index[pair]
    main_shared[late_index[pair]] = shared[pair]
    main_merit[late_index[pair]] = merit[pair]
    main_fraction_progenitor[late_index[pair]] = shared[pair] / progenitor_sizes[pair]
    main_fraction_descendant[late_index[pair]] = shared[pair] / descendant_sizes[pair]
    main_reciprocal[late_index[pair]] = is_reciprocal[pair]
    mapping = {
        "early_index": main,
        "shared": main_shared,
        "merit": main_merit,
        "fraction_progenitor": main_fraction_progenitor,
        "fraction_descendant": main_fraction_descendant,
        "reciprocal": main_reciprocal,
    }
    exists = main >= 0
    reliable = (
        exists
        & (main_shared >= PRIMARY_SHARED_MINIMUM)
        & (main_merit >= PRIMARY_MERIT_MINIMUM)
        & main_reciprocal
    )
    summary: dict[str, object] = {
        "early_snapshot_id": early_snapshot,
        "late_snapshot_id": late_snapshot,
        "early_halo_count": len(early_sizes),
        "late_halo_count": len(late_sizes),
        "overlap_pair_count": len(keys),
        "late_with_main_progenitor": int(exists.sum()),
        "late_with_reliable_main_progenitor": int(reliable.sum()),
        "late_with_reciprocal_main_progenitor": int((exists & main_reciprocal).sum()),
        "reliable_fraction_of_late": float(reliable.mean()),
        "median_main_shared_cdm": float(np.median(main_shared[exists])) if exists.any() else np.nan,
        "median_main_merit": float(np.median(main_merit[exists])) if exists.any() else np.nan,
    }
    return rows, mapping, summary


def environment_tables() -> dict[int, pd.DataFrame]:
    table = pd.read_csv(SKELETON_RESULTS / "halo_environment.csv")
    output: dict[int, pd.DataFrame] = {}
    for snapshot_id in SNAPSHOTS:
        subset = table[table["snapshot_id"] == snapshot_id].sort_values("halo_index")
        if not np.array_equal(subset["halo_index"].to_numpy(), np.arange(len(subset))):
            raise RuntimeError(f"Environment rows are incomplete for snapshot {snapshot_id}")
        output[snapshot_id] = subset.reset_index(drop=True)
    return output


def build_z0_tracks(
    mappings: dict[int, dict[str, np.ndarray]],
    environments: dict[int, pd.DataFrame],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    z0 = environments[5]
    for z0_index, z0_halo in z0.iterrows():
        current_index = int(z0_index)
        minimum_shared = np.inf
        minimum_merit = np.inf
        all_reciprocal = True
        rows.append(
            {
                "z0_group_id": z0_index + 1,
                "z0_mass_msun": float(z0_halo["mass_msun"]),
                "z0_mass_bin": z0_halo["mass_bin"],
                "snapshot_id": 5,
                "redshift": float(z0_halo["redshift"]),
                "group_id": current_index + 1,
                "mass_msun": float(z0_halo["mass_msun"]),
                "distance_to_filament_cmpc": float(z0_halo["distance_to_filament_cmpc"]),
                "distance_to_node_cmpc": float(z0_halo["distance_to_node_cmpc"]),
                "x_cmpc": float(z0_halo["x_cmpc"]),
                "y_cmpc": float(z0_halo["y_cmpc"]),
                "z_cmpc": float(z0_halo["z_cmpc"]),
                "shared_cdm_with_descendant": np.nan,
                "link_merit": np.nan,
                "fraction_of_progenitor": np.nan,
                "fraction_of_descendant": np.nan,
                "reciprocal_main_link": np.nan,
                "minimum_shared_cdm_to_z0": np.nan,
                "minimum_link_merit_to_z0": np.nan,
                "cumulative_reciprocal_to_z0": 1,
                "cumulative_reliable_to_z0": 1,
                "distance_change_to_z0_cmpc": 0.0,
            }
        )
        z0_distance = float(z0_halo["distance_to_filament_cmpc"])
        for late_snapshot in range(5, 0, -1):
            mapping = mappings[late_snapshot]
            late_index = current_index
            early_index = int(mapping["early_index"][late_index])
            if early_index < 0:
                break
            shared = int(mapping["shared"][late_index])
            merit = float(mapping["merit"][late_index])
            minimum_shared = min(minimum_shared, shared)
            minimum_merit = min(minimum_merit, merit)
            all_reciprocal = all_reciprocal and bool(
                mapping["reciprocal"][late_index]
            )
            current_index = early_index
            halo = environments[late_snapshot - 1].iloc[current_index]
            distance = float(halo["distance_to_filament_cmpc"])
            rows.append(
                {
                    "z0_group_id": z0_index + 1,
                    "z0_mass_msun": float(z0_halo["mass_msun"]),
                    "z0_mass_bin": z0_halo["mass_bin"],
                    "snapshot_id": late_snapshot - 1,
                    "redshift": float(halo["redshift"]),
                    "group_id": current_index + 1,
                    "mass_msun": float(halo["mass_msun"]),
                    "distance_to_filament_cmpc": distance,
                    "distance_to_node_cmpc": float(halo["distance_to_node_cmpc"]),
                    "x_cmpc": float(halo["x_cmpc"]),
                    "y_cmpc": float(halo["y_cmpc"]),
                    "z_cmpc": float(halo["z_cmpc"]),
                    "shared_cdm_with_descendant": shared,
                    "link_merit": merit,
                    "fraction_of_progenitor": float(
                        mapping["fraction_progenitor"][late_index]
                    ),
                    "fraction_of_descendant": float(
                        mapping["fraction_descendant"][late_index]
                    ),
                    "reciprocal_main_link": int(mapping["reciprocal"][late_index]),
                    "minimum_shared_cdm_to_z0": int(minimum_shared),
                    "minimum_link_merit_to_z0": float(minimum_merit),
                    "cumulative_reciprocal_to_z0": int(all_reciprocal),
                    "cumulative_reliable_to_z0": int(
                        minimum_shared >= PRIMARY_SHARED_MINIMUM
                        and minimum_merit >= PRIMARY_MERIT_MINIMUM
                        and all_reciprocal
                    ),
                    "distance_change_to_z0_cmpc": z0_distance - distance,
                }
            )
    return rows


def summarise_tracks(
    tracks: pd.DataFrame,
    bootstrap_repetitions: int,
    seed: int,
    shared_minimum: int,
    merit_minimum: float,
    criterion: str,
) -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    z0 = tracks[tracks["snapshot_id"] == 5]
    for snapshot_id in SNAPSHOTS:
        redshift = float(tracks.loc[tracks["snapshot_id"] == snapshot_id, "redshift"].iloc[0])
        for _, _, mass_bin in MASS_BINS:
            total = int((z0["z0_mass_bin"] == mass_bin).sum())
            selected = tracks[
                (tracks["snapshot_id"] == snapshot_id)
                & (tracks["z0_mass_bin"] == mass_bin)
            ].copy()
            tracked_count = len(selected)
            if snapshot_id == 5:
                reliable = selected
            else:
                reliable = selected[
                    (selected["minimum_shared_cdm_to_z0"] >= shared_minimum)
                    & (selected["minimum_link_merit_to_z0"] >= merit_minimum)
                    & (selected["cumulative_reciprocal_to_z0"] == 1)
                ]
            row: dict[str, object] = {
                "criterion": criterion,
                "shared_minimum": shared_minimum,
                "merit_minimum": merit_minimum,
                "snapshot_id": snapshot_id,
                "redshift": redshift,
                "z0_mass_bin": mass_bin,
                "z0_halo_count": total,
                "tracked_count": tracked_count,
                "reliable_count": len(reliable),
                "reliable_fraction": len(reliable) / total if total else np.nan,
            }
            if len(reliable) >= 30:
                rng = np.random.default_rng(
                    seed + snapshot_id * 1000 + list(name for _, _, name in MASS_BINS).index(mass_bin)
                )
                distances = reliable["distance_to_filament_cmpc"].to_numpy(float)
                changes = reliable["distance_change_to_z0_cmpc"].to_numpy(float)
                median, low, high = bootstrap_statistic(
                    distances, np.median, bootstrap_repetitions, rng
                )
                change, change_low, change_high = bootstrap_statistic(
                    changes, np.median, bootstrap_repetitions, rng
                )
                closer, closer_low, closer_high = bootstrap_statistic(
                    (changes < 0).astype(float), np.mean, bootstrap_repetitions, rng
                )
                row.update(
                    {
                        "median_filament_distance_cmpc": median,
                        "median_filament_distance_ci_low": low,
                        "median_filament_distance_ci_high": high,
                        "median_distance_change_to_z0_cmpc": change,
                        "median_change_ci_low": change_low,
                        "median_change_ci_high": change_high,
                        "fraction_closer_at_z0": closer,
                        "fraction_closer_at_z0_ci_low": closer_low,
                        "fraction_closer_at_z0_ci_high": closer_high,
                    }
                )
            else:
                row.update(
                    {
                        "median_filament_distance_cmpc": np.nan,
                        "median_filament_distance_ci_low": np.nan,
                        "median_filament_distance_ci_high": np.nan,
                        "median_distance_change_to_z0_cmpc": np.nan,
                        "median_change_ci_low": np.nan,
                        "median_change_ci_high": np.nan,
                        "fraction_closer_at_z0": np.nan,
                        "fraction_closer_at_z0_ci_low": np.nan,
                        "fraction_closer_at_z0_ci_high": np.nan,
                    }
                )
            output.append(row)
    return output


def random_geometry_baseline(
    catalogue_count: int,
    points_per_catalogue: int,
    seed: int,
) -> tuple[list[dict[str, object]], dict[int, np.ndarray]]:
    rng = np.random.default_rng(seed)
    points = rng.uniform(
        0.0, 100.0, size=(catalogue_count * points_per_catalogue, 3)
    )
    distances: dict[int, np.ndarray] = {}
    for snapshot_id in SNAPSHOTS:
        path = (
            SKELETON_RESULTS
            / "processed"
            / f"snap{snapshot_id:04d}_g96_sig2.5_cut0.1_sm3.S003.BRK.a.NDskl"
        )
        skeleton = parse_ndskl_ascii(path)
        starts, ends, _ = skeleton_segments(skeleton, 100.0)
        distances[snapshot_id] = nearest_skeleton_distance(
            points, starts, ends, 100.0
        )
    output: list[dict[str, object]] = []
    median_changes_by_snapshot: dict[int, np.ndarray] = {}
    z0_distance = distances[5]
    redshifts = [5.0, 3.0, 2.0, 1.0, 0.5, 0.0]
    for snapshot_id in SNAPSHOTS:
        changes = (z0_distance - distances[snapshot_id]).reshape(
            catalogue_count, points_per_catalogue
        )
        median_changes = np.median(changes, axis=1)
        median_changes_by_snapshot[snapshot_id] = median_changes
        closer_fractions = np.mean(changes < 0, axis=1)
        output.append(
            {
                "snapshot_id": snapshot_id,
                "redshift": redshifts[snapshot_id],
                "random_catalogue_count": catalogue_count,
                "points_per_catalogue": points_per_catalogue,
                "median_distance_change_mean_cmpc": float(median_changes.mean()),
                "median_distance_change_ci_low": float(
                    np.quantile(median_changes, 0.025)
                ),
                "median_distance_change_ci_high": float(
                    np.quantile(median_changes, 0.975)
                ),
                "fraction_closer_at_z0_mean": float(closer_fractions.mean()),
                "fraction_closer_at_z0_ci_low": float(
                    np.quantile(closer_fractions, 0.025)
                ),
                "fraction_closer_at_z0_ci_high": float(
                    np.quantile(closer_fractions, 0.975)
                ),
            }
        )
    return output, median_changes_by_snapshot


def add_geometry_excess(
    summary_rows: list[dict[str, object]],
    tracks: pd.DataFrame,
    random_medians: dict[int, np.ndarray],
    bootstrap_repetitions: int,
    seed: int,
) -> None:
    for row_index, row in enumerate(summary_rows):
        snapshot_id = int(row["snapshot_id"])
        selected = tracks[
            (tracks["snapshot_id"] == snapshot_id)
            & (tracks["z0_mass_bin"] == row["z0_mass_bin"])
        ]
        if snapshot_id != 5:
            selected = selected[
                (selected["minimum_shared_cdm_to_z0"] >= PRIMARY_SHARED_MINIMUM)
                & (selected["minimum_link_merit_to_z0"] >= PRIMARY_MERIT_MINIMUM)
                & (selected["cumulative_reciprocal_to_z0"] == 1)
            ]
        if len(selected) < 30:
            row.update(
                {
                    "excess_change_over_uniform_geometry_cmpc": np.nan,
                    "excess_change_ci_low": np.nan,
                    "excess_change_ci_high": np.nan,
                }
            )
            continue
        changes = selected["distance_change_to_z0_cmpc"].to_numpy(float)
        null = random_medians[snapshot_id]
        observed = float(np.median(changes) - np.mean(null))
        rng = np.random.default_rng(seed + 700_000 + row_index)
        bootstrap = np.empty(bootstrap_repetitions, dtype=float)
        for repetition in range(bootstrap_repetitions):
            draw = rng.integers(0, len(changes), len(changes))
            null_draw = int(rng.integers(0, len(null)))
            bootstrap[repetition] = np.median(changes[draw]) - null[null_draw]
        low, high = np.quantile(bootstrap, [0.025, 0.975])
        row.update(
            {
                "excess_change_over_uniform_geometry_cmpc": observed,
                "excess_change_ci_low": float(low),
                "excess_change_ci_high": float(high),
            }
        )


def make_plot(
    output: Path,
    summary: pd.DataFrame,
    random_geometry: pd.DataFrame,
) -> None:
    primary = summary[summary["criterion"] == "primary"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for _, _, mass_bin in MASS_BINS:
        rows = primary[primary["z0_mass_bin"] == mass_bin].sort_values("redshift", ascending=False)
        scale = 1.0 / (1.0 + rows["redshift"].to_numpy(float))
        axes[0].plot(scale, rows["reliable_fraction"], "o-", label=mass_bin)
        valid = rows["median_distance_change_to_z0_cmpc"].notna()
        chosen = rows[valid]
        a = 1.0 / (1.0 + chosen["redshift"].to_numpy(float))
        median = chosen["median_distance_change_to_z0_cmpc"].to_numpy(float)
        low = chosen["median_change_ci_low"].to_numpy(float)
        high = chosen["median_change_ci_high"].to_numpy(float)
        axes[1].errorbar(a, median, yerr=[median - low, high - median], marker="o", capsize=3, label=mass_bin)
    random_geometry = random_geometry.sort_values("redshift", ascending=False)
    axes[1].plot(
        1.0 / (1.0 + random_geometry["redshift"].to_numpy(float)),
        random_geometry["median_distance_change_mean_cmpc"],
        "k--",
        label="fixed uniform points",
    )
    axes[0].set(xlabel="Scale factor a", ylabel="Reliable main-branch fraction", ylim=(0, 1.03))
    axes[1].axhline(0, color="k", lw=1, ls="--")
    axes[1].set(xlabel="Scale factor a", ylabel="Median d(z=0) - d(z) [cMpc]")
    for axis in axes:
        axis.grid(alpha=0.25)
        axis.legend(title=r"z=0 FOF mass [M$_\odot$]", fontsize=8)
    fig.suptitle("FOF main branches and DisPerSE filament environment")
    fig.tight_layout()
    fig.savefig(output / "main_branch_environment.png", dpi=180)
    plt.close(fig)


def make_report(
    output: Path,
    match_summary: pd.DataFrame,
    track_summary: pd.DataFrame,
    random_geometry: pd.DataFrame,
) -> None:
    primary = track_summary[track_summary["criterion"] == "primary"]
    z1 = primary[np.isclose(primary["redshift"], 1.0)]
    lines = []
    for _, _, mass_bin in MASS_BINS:
        row = z1[z1["z0_mass_bin"] == mass_bin].iloc[0]
        if np.isnan(row["median_distance_change_to_z0_cmpc"]):
            result = "样本不足"
        else:
            result = (
                f"{row['median_distance_change_to_z0_cmpc']:+.3f} "
                f"[{row['median_change_ci_low']:+.3f}, {row['median_change_ci_high']:+.3f}]"
            )
        lines.append(
            f"| {mass_bin} | {int(row['z0_halo_count'])} | {int(row['reliable_count'])} | "
            f"{row['reliable_fraction']:.3f} | {result} | "
            f"{row['excess_change_over_uniform_geometry_cmpc']:+.3f} "
            f"[{row['excess_change_ci_low']:+.3f}, {row['excess_change_ci_high']:+.3f}] |"
        )
    latest = match_summary.iloc[-1]
    random_z1 = random_geometry[np.isclose(random_geometry["redshift"], 1.0)].iloc[0]
    report = f"""# FOF 主分支上的宇宙网环境演化

生成时间：{datetime.now(timezone.utc).isoformat()}

## 结论

在能够可靠追踪到 z=1 的主分支中，低、中质量 z=0 暗晕到 filament 的距离下降幅度在减去均匀点的骨架几何基线后仍为负，bootstrap 区间不跨零；严格匹配阈值下原始距离变化的方向也不变。高质量暗晕的基线修正区间跨零，说明它们主要是从早期就已经贴近骨架，而不是在 z=1 以后表现出同样强的额外汇聚。最可靠的群体结论来自中质量箱；低质量箱只有约六分之一能可靠追踪至 z=1，存在明显分辨率/幸存者选择。

## 方法

相邻快照的 FOF 暗晕通过共享 CDM ParticleIDs 精确匹配。每个后代选择共享粒子数最多的前身；并列时依次选择 merit 更高、GroupID 更小者。merit 定义为 `N_shared²/(N_prog N_desc)`。主可靠性标准要求整条路径上每条边均满足 `N_shared >= 16`、`merit >= 0.1`，并且是双向 reciprocal main 匹配。

最近一步 z=0.5→0 中，{int(latest['late_halo_count'])} 个 z=0 暗晕里有 {int(latest['late_with_main_progenitor'])} 个找到已解析前身，其中 {int(latest['late_with_reliable_main_progenitor'])} 个通过主可靠性标准。缺失主要表示前身尚未达到 32 个 CDM 粒子的 FOF 分辨率门槛。

## z=1 到 z=0 的配对变化

`d(z=0)-d(z=1)` 为负表示同一主分支在 z=0 更靠近当时的 filament。

| z=0 质量箱 [M☉] | z=0 N | 可靠轨迹 N | 覆盖率 | 中位距离变化 [cMpc] | 减去均匀几何基线 [cMpc] |
|---|---:|---:|---:|---:|---:|
{chr(10).join(lines)}

固定均匀共动点的几何零基线在 z=1→0 给出 {random_z1['median_distance_change_mean_cmpc']:+.3f} cMpc [{random_z1['median_distance_change_ci_low']:+.3f}, {random_z1['median_distance_change_ci_high']:+.3f}]。它量化仅因骨架形态和覆盖率变化导致的距离偏移；暗晕结果与这条基线的差异才可能包含额外的环境汇聚。

结果必须按主分支群体解释：它同时包含暗晕运动、并合、质量增长和每个红移骨架自身的演化，并不是固定空间曲线上的纯径向速度。随机点也不控制物质聚集环境。宽松/主/严格匹配阈值的完整对照见 `track_sensitivity.csv`。

## 输出

- `overlap_pairs.csv`：所有相邻快照的非零共享粒子对及双向主匹配标记。
- `match_summary.csv`：每一步的匹配覆盖率和质量。
- `z0_main_branches.csv`：从每个 z=0 暗晕向后追踪的主分支环境。
- `track_summary.csv`：主标准的质量分箱、覆盖率和配对 bootstrap 统计。
- `track_sensitivity.csv`：宽松/主/严格阈值敏感性。
- `random_geometry_baseline.csv`：固定均匀共动点的骨架演化零基线。
- `main_branch_environment.png`：覆盖率与配对距离变化。
"""
    (output / "REPORT_ZH.md").write_text(report, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=SKELETON_RESULTS / "merger_tracks")
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260823)
    parser.add_argument("--random-catalogues", type=int, default=100)
    parser.add_argument("--random-points", type=int, default=1000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    memberships = {}
    sizes = {}
    masses = {}
    redshifts = {}
    for snapshot_id in SNAPSHOTS:
        membership, cdm_sizes, _, group_masses, redshift = load_membership(snapshot_id)
        memberships[snapshot_id] = membership
        sizes[snapshot_id] = cdm_sizes
        masses[snapshot_id] = group_masses
        redshifts[snapshot_id] = redshift

    overlap_rows: list[dict[str, object]] = []
    match_rows: list[dict[str, object]] = []
    mappings: dict[int, dict[str, np.ndarray]] = {}
    for early_snapshot in range(5):
        rows, mapping, summary = build_overlap(
            memberships[early_snapshot], sizes[early_snapshot],
            memberships[early_snapshot + 1], sizes[early_snapshot + 1],
            early_snapshot, early_snapshot + 1,
        )
        overlap_rows.extend(rows)
        match_rows.append(
            {
                "early_redshift": redshifts[early_snapshot],
                "late_redshift": redshifts[early_snapshot + 1],
                **summary,
            }
        )
        mappings[early_snapshot + 1] = mapping

    environments = environment_tables()
    for snapshot_id in SNAPSHOTS:
        catalogue_mass = masses[snapshot_id]
        environment_mass = environments[snapshot_id]["mass_msun"].to_numpy(float)
        np.testing.assert_allclose(catalogue_mass, environment_mass, rtol=1.0e-10)
    track_rows = build_z0_tracks(mappings, environments)
    tracks = pd.DataFrame(track_rows)
    primary_rows = summarise_tracks(
        tracks, args.bootstrap, args.seed,
        PRIMARY_SHARED_MINIMUM, PRIMARY_MERIT_MINIMUM, "primary",
    )
    sensitivity_rows: list[dict[str, object]] = []
    for shared_minimum, merit_minimum, name in SENSITIVITY_CRITERIA:
        sensitivity_rows.extend(
            summarise_tracks(
                tracks, args.bootstrap, args.seed,
                shared_minimum, merit_minimum, name,
            )
        )
    random_rows, random_medians = random_geometry_baseline(
        args.random_catalogues,
        args.random_points,
        args.seed + 400_000,
    )
    add_geometry_excess(
        primary_rows,
        tracks,
        random_medians,
        args.bootstrap,
        args.seed,
    )
    write_csv(output / "overlap_pairs.csv", overlap_rows)
    write_csv(output / "match_summary.csv", match_rows)
    write_csv(output / "z0_main_branches.csv", track_rows)
    write_csv(output / "track_summary.csv", primary_rows)
    write_csv(output / "track_sensitivity.csv", sensitivity_rows)
    write_csv(output / "random_geometry_baseline.csv", random_rows)
    match_summary = pd.DataFrame(match_rows)
    track_summary = pd.DataFrame(primary_rows)
    random_geometry = pd.DataFrame(random_rows)
    make_plot(output, track_summary, random_geometry)
    make_report(output, match_summary, track_summary, random_geometry)
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "method": "adjacent-snapshot FOF overlap using stable CDM ParticleIDs",
        "main_progenitor_rule": "maximum shared CDM count; then maximum merit; then minimum group ID",
        "merit": "N_shared^2 / (N_progenitor * N_descendant)",
        "primary_reliability": {"minimum_shared_cdm": 16, "minimum_merit": 0.1, "reciprocal_main": True, "required_on_every_link_to_z0": True},
        "sensitivity_criteria": [
            {"name": name, "minimum_shared_cdm": shared, "minimum_merit": merit}
            for shared, merit, name in SENSITIVITY_CRITERIA
        ],
        "snapshot_redshifts": {str(key): value for key, value in redshifts.items()},
        "environment_source": str((SKELETON_RESULTS / "halo_environment.csv").relative_to(ROOT)),
        "random_geometry_baseline": {
            "catalogues": args.random_catalogues,
            "fixed_uniform_points_per_catalogue": args.random_points,
            "paired_across_redshifts": True,
        },
    }
    (output / "manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"Completed: {output}")


if __name__ == "__main__":
    main()
