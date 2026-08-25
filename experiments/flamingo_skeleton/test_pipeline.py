from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from pipeline import (
    Skeleton,
    disperse_environment,
    minimum_image,
    nearest_skeleton_distance,
    parse_ndskl_ascii,
    postprocess_skeleton,
    run_mse,
    skeleton_geometry,
    skeleton_segments,
    write_ndfield,
)


ROOT = Path(__file__).resolve().parents[2]


def crossing_skeleton() -> Skeleton:
    return Skeleton(
        box_origin=np.zeros(3),
        box_size=np.full(3, 100.0),
        node_types=np.array([2, 3]),
        node_positions=np.array([[99.0, 0.0, 0.0], [0.5, 0.0, 0.0]]),
        node_values=np.array([1.0, 2.0]),
        node_degrees=np.array([1, 1]),
        filament_nodes=np.array([[0, 1]]),
        filament_points=[np.array([[99.0, 0.0, 0.0], [0.5, 0.0, 0.0]])],
    )


def test_minimum_image() -> None:
    displacement = minimum_image(np.array([99.0, -99.0, 49.0]), 100.0)
    np.testing.assert_allclose(displacement, [-1.0, 1.0, 49.0])


def test_periodic_geometry() -> None:
    summary, branches = skeleton_geometry(crossing_skeleton(), 100.0, 32)
    assert summary["filament_count"] == 1
    assert summary["connected_component_count"] == 1
    assert np.isclose(summary["total_length_cmpc"], 1.5)
    assert np.isclose(branches[0]["length_cmpc"], 1.5)


def test_periodic_distance_to_crossing_segment() -> None:
    starts, ends, _ = skeleton_segments(crossing_skeleton(), 100.0)
    points = np.array([[0.0, 1.0, 0.0], [50.0, 0.0, 0.0]])
    distances = nearest_skeleton_distance(points, starts, ends, 100.0)
    np.testing.assert_allclose(distances, [1.0, 49.0])


def test_installed_disperse_roundtrip(tmp_path: Path) -> None:
    rng = np.random.default_rng(8128)
    field = gaussian_filter(rng.normal(size=(24, 24, 24)), 2.0, mode="wrap")
    field = field / field.std()
    field_path = tmp_path / "synthetic.ND"
    write_ndfield(field_path, field, 24.0, "periodic test field")
    raw = run_mse(
        field_path,
        tmp_path / "raw",
        tmp_path / "logs",
        "synthetic",
        (0.1, 0.2),
        ROOT / "envs/disperse/bin/mse",
        disperse_environment(ROOT / "envs/disperse-build/lib"),
        2,
    )
    assert raw[0.2].is_file()
    raw = raw[0.1]
    processed = postprocess_skeleton(
        raw,
        tmp_path / "processed",
        tmp_path / "logs",
        "synthetic_processed",
        3,
        ROOT / "envs/disperse/bin/skelconv",
        disperse_environment(ROOT / "envs/disperse-build/lib"),
    )
    skeleton = parse_ndskl_ascii(processed)
    summary, _ = skeleton_geometry(skeleton, 24.0, 24)
    assert summary["node_count"] > 0
    assert summary["filament_count"] > 0
    assert np.isfinite(summary["total_length_cmpc"])
