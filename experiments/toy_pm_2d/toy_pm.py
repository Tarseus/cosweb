"""Small deterministic 2-D periodic particle-mesh gravity teaching model."""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def lattice(n: int) -> np.ndarray:
    q = (np.arange(n) + 0.5) / n
    x, y = np.meshgrid(q, q, indexing="ij")
    return np.column_stack((x.ravel(), y.ravel()))


def gaussian_displacement(n: int, amplitude_cells: float, seed: int) -> np.ndarray:
    """Return an irrotational displacement derived from a Gaussian density field."""
    rng = np.random.default_rng(seed)
    delta = rng.normal(size=(n, n))
    delta -= delta.mean()
    dk = np.fft.fft2(delta)
    k = 2 * np.pi * np.fft.fftfreq(n, d=1 / n)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    k2 = kx * kx + ky * ky
    k2[0, 0] = 1.0
    # div(s) = -delta, so s_k = i k delta_k / k^2.
    sx = np.fft.ifft2(1j * kx * dk / k2).real
    sy = np.fft.ifft2(1j * ky * dk / k2).real
    s = np.stack((sx, sy), axis=-1)
    rms = np.sqrt(np.mean(np.sum(s * s, axis=-1)))
    s *= (amplitude_cells / n) / rms
    return s.reshape(-1, 2)


def cic_density(pos: np.ndarray, nmesh: int) -> np.ndarray:
    u = pos * nmesh - 0.5
    i0 = np.floor(u).astype(np.int64)
    f = u - i0
    rho = np.zeros((nmesh, nmesh), dtype=np.float64)
    for dx in (0, 1):
        for dy in (0, 1):
            w = (f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1])
            np.add.at(rho, ((i0[:, 0] + dx) % nmesh, (i0[:, 1] + dy) % nmesh), w)
    return rho / rho.mean()


def acceleration(pos: np.ndarray, nmesh: int) -> tuple[np.ndarray, np.ndarray]:
    rho = cic_density(pos, nmesh)
    delta = rho - 1.0
    dk = np.fft.fft2(delta)
    k = 2 * np.pi * np.fft.fftfreq(nmesh, d=1 / nmesh)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    k2 = kx * kx + ky * ky
    k2[0, 0] = 1.0
    phi_k = -dk / k2
    ax = np.fft.ifft2(-1j * kx * phi_k).real
    ay = np.fft.ifft2(-1j * ky * phi_k).real

    u = pos * nmesh - 0.5
    i0 = np.floor(u).astype(np.int64)
    f = u - i0
    acc = np.zeros_like(pos)
    for dx in (0, 1):
        for dy in (0, 1):
            w = (f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1])
            ix, iy = (i0[:, 0] + dx) % nmesh, (i0[:, 1] + dy) % nmesh
            acc[:, 0] += w * ax[ix, iy]
            acc[:, 1] += w * ay[ix, iy]
    return acc, rho


def radial_power(delta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = delta.shape[0]
    p2 = np.abs(np.fft.fft2(delta) / delta.size) ** 2
    m = np.fft.fftfreq(n) * n
    mx, my = np.meshgrid(m, m, indexing="ij")
    shell = np.floor(np.sqrt(mx * mx + my * my)).astype(int)
    max_shell = n // 2
    counts = np.bincount(shell.ravel(), minlength=max_shell + 1)[: max_shell + 1]
    power = np.bincount(shell.ravel(), weights=p2.ravel(), minlength=max_shell + 1)[: max_shell + 1]
    power = np.divide(power, counts, out=np.zeros_like(power), where=counts > 0)
    return np.arange(1, max_shell + 1), power[1:]


def run_case(n: int, steps: int, dt: float, perturbed: bool, seed: int, amplitude: float):
    pos = lattice(n)
    if perturbed:
        pos = (pos + gaussian_displacement(n, amplitude, seed)) % 1.0
    initial_pos = pos.copy()
    vel = np.zeros_like(pos)
    acc, rho0 = acceleration(pos, n)
    rows = []
    for step in range(steps + 1):
        rho = cic_density(pos, n)
        delta = rho - 1
        rows.append((step, step * dt, float(delta.std()), float(np.max(np.abs(delta)))))
        if step == steps:
            break
        vel += 0.5 * dt * acc
        pos = (pos + dt * vel) % 1.0
        acc, _ = acceleration(pos, n)
        vel += 0.5 * dt * acc
    return initial_pos, pos, rho0, rho, np.asarray(rows)


def save_outputs(out: Path, args: argparse.Namespace) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for name, perturbed in (("uniform", False), ("perturbed", True)):
        initial_pos, final_pos, rho0, rhof, metrics = run_case(
            args.n, args.steps, args.dt, perturbed, args.seed, args.amplitude
        )
        np.savez_compressed(out / f"{name}_state.npz", initial_pos=initial_pos, final_pos=final_pos,
                           initial_density=rho0, final_density=rhof, metrics=metrics)
        with (out / f"{name}_metrics.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["step", "time", "delta_rms", "delta_max_abs"])
            writer.writerows(metrics)
        results[name] = (rho0, rhof, metrics)

    fig, axes = plt.subplots(2, 2, figsize=(9, 8), constrained_layout=True)
    vmax = max(np.max(r) for pair in results.values() for r in pair[:2])
    for row, name in enumerate(("uniform", "perturbed")):
        for col, title in enumerate(("initial", "final")):
            im = axes[row, col].imshow(results[name][col].T, origin="lower", extent=(0, 1, 0, 1),
                                       cmap="magma", vmin=0, vmax=vmax)
            axes[row, col].set_title(f"{name}: {title} density")
    fig.colorbar(im, ax=axes, label=r"$\rho/\bar{\rho}$", shrink=0.8)
    fig.savefig(out / "density_comparison.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name in ("uniform", "perturbed"):
        m = results[name][2]
        ax.plot(m[:, 1], m[:, 2], label=name)
    ax.set(xlabel="dimensionless time", ylabel=r"RMS density contrast $\sigma_\delta$", yscale="symlog", title="Growth of density contrast")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "density_contrast.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name in ("uniform", "perturbed"):
        for idx, style in ((0, "--"), (1, "-")):
            k, p = radial_power(results[name][idx] - 1)
            ax.loglog(k, np.maximum(p, 1e-30), style, label=f"{name} {'initial' if idx == 0 else 'final'}")
    ax.set(xlabel="integer wave-number shell k", ylabel="mean power", title="Isotropic density power spectrum")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "power_spectrum.png", dpi=150)
    plt.close(fig)

    summary = {
        "parameters": vars(args) | {"out": str(out)},
        "uniform_initial_rms": float(results["uniform"][2][0, 2]),
        "uniform_final_rms": float(results["uniform"][2][-1, 2]),
        "perturbed_initial_rms": float(results["perturbed"][2][0, 2]),
        "perturbed_final_rms": float(results["perturbed"][2][-1, 2]),
        "particle_count": args.n * args.n,
        "mass_sum_each_snapshot": float(args.n * args.n),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=128, help="particles per side and mesh size")
    parser.add_argument("--steps", type=int, default=160)
    parser.add_argument("--dt", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=20210818)
    parser.add_argument("--amplitude", type=float, default=0.05, help="displacement RMS in cell units")
    parser.add_argument("--out", type=Path, default=Path("outputs/formal"))
    args = parser.parse_args()
    start = time.perf_counter()
    summary = save_outputs(args.out, args)
    summary["elapsed_seconds"] = time.perf_counter() - start
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
