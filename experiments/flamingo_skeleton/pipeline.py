#!/usr/bin/env python3
"""Core utilities for periodic FLAMINGO DisPerSE skeleton analysis."""

from __future__ import annotations

from dataclasses import dataclass
import csv
import os
from pathlib import Path
import struct
import subprocess
from typing import Iterable

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import spearmanr


BOX_SIZE_EXPECTED = 100.0
CDM_COUNT_EXPECTED = 729_000
MASS_BINS = (
    (1.0e12, 3.0e12, "1e12-3e12"),
    (3.0e12, 1.0e13, "3e12-1e13"),
    (1.0e13, np.inf, ">=1e13"),
)
DISTANCE_THRESHOLDS = (1.0, 2.0, 5.0)


@dataclass
class Skeleton:
    box_origin: np.ndarray
    box_size: np.ndarray
    node_types: np.ndarray
    node_positions: np.ndarray
    node_values: np.ndarray
    node_degrees: np.ndarray
    filament_nodes: np.ndarray
    filament_points: list[np.ndarray]


class UnionFind:
    def __init__(self, size: int) -> None:
        self.parent = np.arange(size, dtype=np.int64)
        self.rank = np.zeros(size, dtype=np.int8)

    def find(self, item: int) -> int:
        root = item
        while self.parent[root] != root:
            root = int(self.parent[root])
        while self.parent[item] != item:
            parent = int(self.parent[item])
            self.parent[item] = root
            item = parent
        return root

    def union(self, first: int, second: int) -> None:
        root_first = self.find(first)
        root_second = self.find(second)
        if root_first == root_second:
            return
        if self.rank[root_first] < self.rank[root_second]:
            root_first, root_second = root_second, root_first
        self.parent[root_second] = root_first
        if self.rank[root_first] == self.rank[root_second]:
            self.rank[root_first] += 1


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_cdm(snapshot_path: Path) -> tuple[np.ndarray, float, float]:
    with h5py.File(snapshot_path, "r") as snapshot:
        coordinates = snapshot["PartType1/Coordinates"][:]
        box_size = float(np.asarray(snapshot["Header"].attrs["BoxSize"]).flat[0])
        redshift = float(np.asarray(snapshot["Header"].attrs["Redshift"]).flat[0])
    if coordinates.shape != (CDM_COUNT_EXPECTED, 3):
        raise RuntimeError(
            f"Unexpected CDM array {coordinates.shape} in {snapshot_path}"
        )
    if not np.isfinite(coordinates).all():
        raise RuntimeError(f"Non-finite CDM coordinates in {snapshot_path}")
    if not np.isclose(box_size, BOX_SIZE_EXPECTED, atol=1.0e-5):
        raise RuntimeError(f"Unexpected box size {box_size} in {snapshot_path}")
    return coordinates, box_size, redshift


def read_fof(catalogue_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with h5py.File(catalogue_path, "r") as catalogue:
        centres = catalogue["Groups/Centres"][:]
        masses = catalogue["Groups/Masses"][:] * 1.0e10
        radii = catalogue["Groups/Radii"][:]
    if not (len(centres) == len(masses) == len(radii)):
        raise RuntimeError(f"FOF field length mismatch in {catalogue_path}")
    if not (
        np.isfinite(centres).all()
        and np.isfinite(masses).all()
        and np.isfinite(radii).all()
    ):
        raise RuntimeError(f"Non-finite FOF value in {catalogue_path}")
    return centres, masses, radii


def cic_number_density(
    coordinates: np.ndarray, box_size: float, grid_size: int
) -> np.ndarray:
    grid_coordinates = np.mod(coordinates / box_size * grid_size, grid_size)
    lower = np.floor(grid_coordinates).astype(np.int64)
    fraction = grid_coordinates - lower
    flat_grid = np.zeros(grid_size**3, dtype=np.float64)
    for dx in (0, 1):
        wx = fraction[:, 0] if dx else 1.0 - fraction[:, 0]
        ix = (lower[:, 0] + dx) % grid_size
        for dy in (0, 1):
            wy = fraction[:, 1] if dy else 1.0 - fraction[:, 1]
            iy = (lower[:, 1] + dy) % grid_size
            for dz in (0, 1):
                wz = fraction[:, 2] if dz else 1.0 - fraction[:, 2]
                iz = (lower[:, 2] + dz) % grid_size
                flat_index = (ix * grid_size + iy) * grid_size + iz
                flat_grid += np.bincount(
                    flat_index,
                    weights=wx * wy * wz,
                    minlength=grid_size**3,
                )
    if not np.isclose(flat_grid.sum(), len(coordinates), atol=1.0e-6, rtol=0.0):
        raise RuntimeError("CIC deposition failed particle-number conservation")
    return flat_grid.reshape((grid_size,) * 3)


def log_density_field(
    coordinates: np.ndarray,
    box_size: float,
    grid_size: int,
    smoothing_cmpc: float,
) -> np.ndarray:
    counts = cic_number_density(coordinates, box_size, grid_size)
    sigma_cells = smoothing_cmpc / (box_size / grid_size)
    smoothed = gaussian_filter(counts, sigma=sigma_cells, mode="wrap")
    field = np.log10(np.maximum(smoothed / smoothed.mean(), np.finfo(float).tiny))
    if not np.isfinite(field).all():
        raise RuntimeError("Smoothed density field contains non-finite values")
    return field


def write_ndfield(
    path: Path,
    field: np.ndarray,
    box_size: float,
    comment: str,
) -> None:
    """Write DisPerSE's native little-endian NDfield format.

    DisPerSE indexes the first coordinate fastest, hence the Fortran-order
    flattening of the NumPy array.
    """
    if field.ndim != 3 or len(set(field.shape)) != 1:
        raise ValueError(f"Expected a cubic 3-D field, found {field.shape}")
    path.parent.mkdir(parents=True, exist_ok=True)
    values = np.asarray(field, dtype="<f4").ravel(order="F")
    dimensions = list(field.shape) + [0] * 17
    origin = [0.0, 0.0, 0.0] + [0.0] * 17
    extent = [box_size, box_size, box_size] + [0.0] * 17
    header_size = 4 * (20 + 3) + 8 * (2 * 20) + 160 + 80
    comment_bytes = comment.encode("utf-8")[:79].ljust(80, b"\0")
    data = values.tobytes()
    with path.open("wb") as handle:
        write_int = lambda value: handle.write(struct.pack("<i", value))
        write_int(16)
        handle.write(b"NDFIELD" + b"\0" * 9)
        write_int(16)
        write_int(header_size)
        handle.write(comment_bytes)
        write_int(3)
        handle.write(struct.pack("<20i", *dimensions))
        write_int(0)  # regular grid, not particle coordinates
        write_int(1 << 8)  # ND_FLOAT
        handle.write(struct.pack("<20d", *origin))
        handle.write(struct.pack("<20d", *extent))
        handle.write(b"\0" * 160)
        write_int(header_size)
        write_int(len(data))
        handle.write(data)
        write_int(len(data))


def disperse_environment(library_directory: Path) -> dict[str, str]:
    environment = os.environ.copy()
    old_value = environment.get("LD_LIBRARY_PATH", "")
    environment["LD_LIBRARY_PATH"] = (
        str(library_directory) + (":" + old_value if old_value else "")
    )
    return environment


def run_logged(
    command: list[str],
    log_path: Path,
    environment: dict[str, str],
) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8") as log:
        log.write("command: " + " ".join(command) + "\n\n")
        log.flush()
        subprocess.run(
            command,
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=environment,
        )


def cut_label(value: float) -> str:
    return f"{value:g}"


def run_mse(
    field_path: Path,
    raw_directory: Path,
    log_directory: Path,
    stem: str,
    cuts: Iterable[float],
    mse_binary: Path,
    environment: dict[str, str],
    threads: int,
) -> dict[float, Path]:
    cuts = tuple(float(value) for value in cuts)
    outputs = {
        cut: raw_directory / f"{stem}_c{cut_label(cut)}.up.NDskl"
        for cut in cuts
    }
    raw_directory.mkdir(parents=True, exist_ok=True)
    run_environment = environment.copy()
    run_environment["OMP_NUM_THREADS"] = str(threads)
    # Although 0.9.25 documents list-valued -cut, its skeleton-dump loop reuses
    # the outer threshold index (mse.cpp), skipping/repeating cuts.  Independent
    # invocations are the safe and reproducible path for multiple thresholds.
    for cut, output in outputs.items():
        if output.is_file() and output.stat().st_size > 0:
            continue
        staging_directory = raw_directory / ".staging"
        staging_directory.mkdir(parents=True, exist_ok=True)
        staged_output = staging_directory / output.name
        command = [
            str(mse_binary),
            str(field_path),
            "-outDir",
            str(staging_directory),
            "-outName",
            stem,
            "-periodicity",
            "111",
            "-cut",
            cut_label(cut),
            "-upSkl",
            "-forceLoops",
            "-nthreads",
            str(threads),
            "-no_saveMSC",
        ]
        run_logged(
            command,
            log_directory / f"{stem}_cut{cut_label(cut)}_mse.log",
            run_environment,
        )
        if not staged_output.is_file() or staged_output.stat().st_size == 0:
            raise RuntimeError(f"DisPerSE did not create {staged_output}")
        os.replace(staged_output, output)
    missing = [path for path in outputs.values() if not path.is_file()]
    if missing:
        raise RuntimeError(f"DisPerSE did not create expected skeletons: {missing}")
    return outputs


def postprocess_skeleton(
    raw_path: Path,
    processed_directory: Path,
    log_directory: Path,
    stem: str,
    smooth_iterations: int,
    skelconv_binary: Path,
    environment: dict[str, str],
) -> Path:
    processed_directory.mkdir(parents=True, exist_ok=True)
    tag = f".S{smooth_iterations:03d}" if smooth_iterations else ""
    output = processed_directory / f"{stem}{tag}.BRK.a.NDskl"
    if output.is_file() and output.stat().st_size > 0:
        return output
    staging_directory = processed_directory / ".staging"
    staging_directory.mkdir(parents=True, exist_ok=True)
    staged_output = staging_directory / output.name
    command = [str(skelconv_binary), str(raw_path)]
    if smooth_iterations:
        command.extend(["-smooth", str(smooth_iterations)])
    # Smoothing must precede breakdown for DisPerSE 0.9.25 stability.
    command.extend(
        [
            "-breakdown",
            "-to",
            "NDskl_ascii",
            "-outDir",
            str(staging_directory),
            "-outName",
            stem,
        ]
    )
    run_logged(
        command,
        log_directory / f"{stem}_smooth{smooth_iterations}_skelconv.log",
        environment,
    )
    if not staged_output.is_file() or staged_output.stat().st_size == 0:
        raise RuntimeError(f"skelconv did not create {staged_output}")
    os.replace(staged_output, output)
    return output


def parse_ndskl_ascii(path: Path) -> Skeleton:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines()]
    if not lines or lines[0] != "ANDSKEL":
        raise ValueError(f"Not an ASCII NDskl file: {path}")
    ndims = int(lines[1])
    if ndims != 3:
        raise ValueError(f"Expected a 3-D skeleton, found {ndims}D")
    bbox_index = next(i for i, line in enumerate(lines) if line.startswith("BBOX"))
    bbox_values = (
        lines[bbox_index]
        .replace("BBOX", "")
        .replace("[", " ")
        .replace("]", " ")
        .replace(",", " ")
        .split()
    )
    if len(bbox_values) != 6:
        raise ValueError(f"Malformed BBOX in {path}")
    bbox_numbers = np.array([float(value) for value in bbox_values])
    box_origin = bbox_numbers[:3]
    box_size = bbox_numbers[3:]

    critical_index = lines.index("[CRITICAL POINTS]")
    node_count = int(lines[critical_index + 1])
    cursor = critical_index + 2
    node_types = np.empty(node_count, dtype=np.int16)
    node_positions = np.empty((node_count, 3), dtype=float)
    node_values = np.empty(node_count, dtype=float)
    node_degrees = np.empty(node_count, dtype=np.int32)
    node_connections: list[list[tuple[int, int]]] = []
    for node_index in range(node_count):
        fields = lines[cursor].split()
        cursor += 1
        if len(fields) < 7:
            raise ValueError(f"Malformed critical point {node_index} in {path}")
        node_types[node_index] = int(fields[0])
        node_positions[node_index] = [float(value) for value in fields[1:4]]
        node_values[node_index] = float(fields[4])
        degree = int(lines[cursor])
        cursor += 1
        node_degrees[node_index] = degree
        connections = []
        for _ in range(degree):
            destination, filament_id = (int(value) for value in lines[cursor].split())
            cursor += 1
            connections.append((destination, filament_id))
        node_connections.append(connections)

    if lines[cursor] != "[FILAMENTS]":
        raise ValueError(f"Missing filament section in {path}")
    filament_count = int(lines[cursor + 1])
    cursor += 2
    filament_nodes = np.empty((filament_count, 2), dtype=np.int64)
    filament_points: list[np.ndarray] = []
    for filament_index in range(filament_count):
        first, second, sample_count = (
            int(value) for value in lines[cursor].split()
        )
        cursor += 1
        if not (0 <= first < node_count and 0 <= second < node_count):
            raise ValueError(f"Invalid filament endpoint in {path}")
        points = np.array(
            [
                [float(value) for value in lines[cursor + offset].split()]
                for offset in range(sample_count)
            ],
            dtype=float,
        )
        cursor += sample_count
        if points.shape != (sample_count, 3) or sample_count < 2:
            raise ValueError(f"Malformed filament {filament_index} in {path}")
        filament_nodes[filament_index] = [first, second]
        filament_points.append(points)

    graph_degrees = np.zeros(node_count, dtype=int)
    for first, second in filament_nodes:
        graph_degrees[first] += 1
        graph_degrees[second] += 1
    if not np.array_equal(graph_degrees, node_degrees):
        raise ValueError(f"Node degree mismatch in {path}")
    for node_index, connections in enumerate(node_connections):
        for destination, filament_id in connections:
            if not (0 <= destination < node_count and 0 <= filament_id < filament_count):
                raise ValueError(f"Invalid node connection in {path}")
            if node_index not in filament_nodes[filament_id]:
                raise ValueError(f"Connection-filament mismatch in {path}")
    if not (
        np.isfinite(node_positions).all()
        and np.isfinite(node_values).all()
        and all(np.isfinite(points).all() for points in filament_points)
    ):
        raise ValueError(f"Non-finite skeleton coordinate in {path}")
    return Skeleton(
        box_origin=box_origin,
        box_size=box_size,
        node_types=node_types,
        node_positions=node_positions,
        node_values=node_values,
        node_degrees=node_degrees,
        filament_nodes=filament_nodes,
        filament_points=filament_points,
    )


def minimum_image(displacement: np.ndarray, box_size: float) -> np.ndarray:
    return displacement - box_size * np.rint(displacement / box_size)


def skeleton_segments(
    skeleton: Skeleton,
    box_size: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    starts: list[np.ndarray] = []
    ends: list[np.ndarray] = []
    filament_ids: list[int] = []
    for filament_id, points in enumerate(skeleton.filament_points):
        for first, second in zip(points[:-1], points[1:]):
            displacement = minimum_image(second - first, box_size)
            if np.linalg.norm(displacement) <= 1.0e-12:
                continue
            starts.append(np.mod(first, box_size))
            ends.append(np.mod(first + displacement, box_size))
            filament_ids.append(filament_id)
    if not starts:
        raise ValueError("Skeleton has no non-zero segments")
    return np.array(starts), np.array(ends), np.array(filament_ids, dtype=int)


def skeleton_geometry(
    skeleton: Skeleton,
    box_size: float,
    grid_size: int,
) -> tuple[dict[str, float | int], list[dict[str, float | int]]]:
    filament_lengths = np.empty(len(skeleton.filament_points), dtype=float)
    max_segment_length = 0.0
    branch_rows: list[dict[str, float | int]] = []
    for filament_id, (nodes, points) in enumerate(
        zip(skeleton.filament_nodes, skeleton.filament_points)
    ):
        displacements = minimum_image(np.diff(points, axis=0), box_size)
        segment_lengths = np.linalg.norm(displacements, axis=1)
        length = float(segment_lengths.sum())
        filament_lengths[filament_id] = length
        max_segment_length = max(max_segment_length, float(segment_lengths.max()))
        first, second = (int(value) for value in nodes)
        branch_rows.append(
            {
                "filament_id": filament_id,
                "first_node": first,
                "second_node": second,
                "first_type": int(skeleton.node_types[first]),
                "second_type": int(skeleton.node_types[second]),
                "sample_count": len(points),
                "length_cmpc": length,
            }
        )
    cell_size = box_size / grid_size
    # skelconv smoothing can move consecutive samples by several cells.  Five
    # cells still rejects an unwrapped periodic jump while accepting the
    # measured 2.78-cell maximum in the real 96^3 pilot.
    if max_segment_length > 5.0 * cell_size:
        raise RuntimeError(
            f"A skeleton segment is {max_segment_length:.3f} cMpc, larger than "
            f"5 cells ({5.0 * cell_size:.3f} cMpc)"
        )
    union_find = UnionFind(len(skeleton.node_positions))
    for first, second in skeleton.filament_nodes:
        union_find.union(int(first), int(second))
    component_lengths: dict[int, float] = {}
    for length, (first, _) in zip(filament_lengths, skeleton.filament_nodes):
        root = union_find.find(int(first))
        component_lengths[root] = component_lengths.get(root, 0.0) + float(length)
    total_length = float(filament_lengths.sum())
    lcc_length = max(component_lengths.values()) if component_lengths else 0.0
    volume = box_size**3
    summary: dict[str, float | int] = {
        "node_count": len(skeleton.node_positions),
        "filament_count": len(filament_lengths),
        "segment_count": int(sum(len(points) - 1 for points in skeleton.filament_points)),
        "total_length_cmpc": total_length,
        "length_density_cmpc_per_cmpc3": total_length / volume,
        "median_filament_length_cmpc": float(np.median(filament_lengths)),
        "p90_filament_length_cmpc": float(np.quantile(filament_lengths, 0.9)),
        "maximum_filament_length_cmpc": float(filament_lengths.max()),
        "mean_node_degree": float(skeleton.node_degrees.mean()),
        "maximum_node_degree": int(skeleton.node_degrees.max()),
        "connected_component_count": len(component_lengths),
        "largest_component_length_fraction": lcc_length / total_length,
        "max_segment_length_cmpc": max_segment_length,
    }
    return summary, branch_rows


def point_to_segment_distance(
    point: np.ndarray,
    starts: np.ndarray,
    ends: np.ndarray,
    box_size: float,
) -> np.ndarray:
    displacement = minimum_image(ends - starts, box_size)
    starts_near = point + minimum_image(starts - point, box_size)
    denominator = np.einsum("ij,ij->i", displacement, displacement)
    projection = np.einsum("ij,ij->i", point - starts_near, displacement)
    parameter = np.clip(projection / denominator, 0.0, 1.0)
    closest = starts_near + parameter[:, None] * displacement
    return np.linalg.norm(closest - point, axis=1)


def nearest_skeleton_distance(
    points: np.ndarray,
    starts: np.ndarray,
    ends: np.ndarray,
    box_size: float,
) -> np.ndarray:
    """Exact periodic point-to-polyline distances with midpoint pruning."""
    points = np.mod(np.asarray(points, dtype=float), box_size)
    displacement = minimum_image(ends - starts, box_size)
    segment_lengths = np.linalg.norm(displacement, axis=1)
    maximum_half_length = 0.5 * float(segment_lengths.max())
    midpoints = np.mod(starts + 0.5 * displacement, box_size)
    tree = cKDTree(midpoints, boxsize=box_size)
    _, nearest_indices = tree.query(points, k=1, workers=-1)
    initial = np.empty(len(points), dtype=float)
    for index, (point, segment_index) in enumerate(zip(points, nearest_indices)):
        initial[index] = point_to_segment_distance(
            point,
            starts[segment_index : segment_index + 1],
            ends[segment_index : segment_index + 1],
            box_size,
        )[0]
    candidate_lists = tree.query_ball_point(
        points,
        initial + maximum_half_length + 1.0e-12,
        workers=-1,
    )
    distances = np.empty(len(points), dtype=float)
    for index, (point, candidates) in enumerate(zip(points, candidate_lists)):
        candidate_array = np.asarray(candidates, dtype=int)
        distances[index] = float(
            point_to_segment_distance(
                point,
                starts[candidate_array],
                ends[candidate_array],
                box_size,
            ).min()
        )
    return distances


def nearest_node_distance(
    points: np.ndarray,
    node_positions: np.ndarray,
    box_size: float,
) -> np.ndarray:
    tree = cKDTree(np.mod(node_positions, box_size), boxsize=box_size)
    distances, _ = tree.query(np.mod(points, box_size), k=1, workers=-1)
    return distances


def mass_bin_name(mass: float) -> str:
    for lower, upper, name in MASS_BINS:
        if lower <= mass < upper:
            return name
    return "below-resolution-range"


def bootstrap_statistic(
    values: np.ndarray,
    statistic,
    repetitions: int,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    observed = float(statistic(values))
    samples = np.empty(repetitions, dtype=float)
    for index in range(repetitions):
        draw = rng.integers(0, len(values), len(values))
        samples[index] = statistic(values[draw])
    lower, upper = np.quantile(samples, [0.025, 0.975])
    return observed, float(lower), float(upper)


def halo_environment(
    centres: np.ndarray,
    masses: np.ndarray,
    radii: np.ndarray,
    skeleton: Skeleton,
    box_size: float,
) -> list[dict[str, float | int | str]]:
    starts, ends, _ = skeleton_segments(skeleton, box_size)
    filament_distances = nearest_skeleton_distance(centres, starts, ends, box_size)
    node_distances = nearest_node_distance(centres, skeleton.node_positions, box_size)
    rows: list[dict[str, float | int | str]] = []
    for index in range(len(centres)):
        row: dict[str, float | int | str] = {
            "halo_index": index,
            "mass_msun": float(masses[index]),
            "radius_cmpc": float(radii[index]),
            "x_cmpc": float(centres[index, 0]),
            "y_cmpc": float(centres[index, 1]),
            "z_cmpc": float(centres[index, 2]),
            "mass_bin": mass_bin_name(float(masses[index])),
            "distance_to_filament_cmpc": float(filament_distances[index]),
            "distance_to_node_cmpc": float(node_distances[index]),
        }
        for threshold in DISTANCE_THRESHOLDS:
            row[f"within_{threshold:g}_cmpc"] = int(
                filament_distances[index] <= threshold
            )
        rows.append(row)
    return rows


def summarise_halo_bins(
    rows: list[dict[str, object]],
    redshift: float,
    bootstrap_repetitions: int,
    seed: int,
) -> list[dict[str, float | int | str]]:
    output: list[dict[str, float | int | str]] = []
    rng = np.random.default_rng(seed + int(round(redshift * 1000)))
    for _, _, name in MASS_BINS:
        selected = [row for row in rows if row["mass_bin"] == name]
        if len(selected) < 30:
            continue
        filament = np.array(
            [row["distance_to_filament_cmpc"] for row in selected], dtype=float
        )
        node = np.array([row["distance_to_node_cmpc"] for row in selected], dtype=float)
        fil_med, fil_low, fil_high = bootstrap_statistic(
            filament, np.median, bootstrap_repetitions, rng
        )
        node_med, node_low, node_high = bootstrap_statistic(
            node, np.median, bootstrap_repetitions, rng
        )
        result: dict[str, float | int | str] = {
            "redshift": redshift,
            "mass_bin": name,
            "halo_count": len(selected),
            "median_filament_distance_cmpc": fil_med,
            "median_filament_distance_ci_low": fil_low,
            "median_filament_distance_ci_high": fil_high,
            "median_node_distance_cmpc": node_med,
            "median_node_distance_ci_low": node_low,
            "median_node_distance_ci_high": node_high,
        }
        for threshold in DISTANCE_THRESHOLDS:
            indicator = filament <= threshold
            value, lower, upper = bootstrap_statistic(
                indicator.astype(float), np.mean, bootstrap_repetitions, rng
            )
            result[f"fraction_within_{threshold:g}_cmpc"] = value
            result[f"fraction_within_{threshold:g}_cmpc_ci_low"] = lower
            result[f"fraction_within_{threshold:g}_cmpc_ci_high"] = upper
        output.append(result)
    return output


def summarise_mass_correlation(
    rows: list[dict[str, object]],
    redshift: float,
    bootstrap_repetitions: int,
    seed: int,
) -> dict[str, float | int] | None:
    if len(rows) < 30:
        return None
    masses = np.log10(np.array([row["mass_msun"] for row in rows], dtype=float))
    distances = np.array(
        [row["distance_to_filament_cmpc"] for row in rows], dtype=float
    )
    rho = float(spearmanr(masses, distances).statistic)
    rng = np.random.default_rng(seed + 100_000 + int(round(redshift * 1000)))
    bootstrap = np.empty(bootstrap_repetitions, dtype=float)
    for index in range(bootstrap_repetitions):
        draw = rng.integers(0, len(rows), len(rows))
        bootstrap[index] = spearmanr(masses[draw], distances[draw]).statistic
    lower, upper = np.nanquantile(bootstrap, [0.025, 0.975])
    return {
        "redshift": redshift,
        "halo_count": len(rows),
        "spearman_logmass_filament_distance": rho,
        "spearman_ci_low": float(lower),
        "spearman_ci_high": float(upper),
    }


def random_point_baseline(
    halo_count: int,
    skeleton: Skeleton,
    box_size: float,
    catalogue_count: int,
    seed: int,
) -> dict[str, float | int]:
    rng = np.random.default_rng(seed)
    points = rng.uniform(0.0, box_size, size=(catalogue_count * halo_count, 3))
    starts, ends, _ = skeleton_segments(skeleton, box_size)
    distances = nearest_skeleton_distance(points, starts, ends, box_size)
    distances = distances.reshape(catalogue_count, halo_count)
    medians = np.median(distances, axis=1)
    result: dict[str, float | int] = {
        "random_catalogue_count": catalogue_count,
        "points_per_catalogue": halo_count,
        "median_distance_mean_cmpc": float(medians.mean()),
        "median_distance_ci_low": float(np.quantile(medians, 0.025)),
        "median_distance_ci_high": float(np.quantile(medians, 0.975)),
    }
    for threshold in DISTANCE_THRESHOLDS:
        fractions = np.mean(distances <= threshold, axis=1)
        result[f"fraction_within_{threshold:g}_cmpc_mean"] = float(fractions.mean())
        result[f"fraction_within_{threshold:g}_cmpc_ci_low"] = float(
            np.quantile(fractions, 0.025)
        )
        result[f"fraction_within_{threshold:g}_cmpc_ci_high"] = float(
            np.quantile(fractions, 0.975)
        )
    return result
