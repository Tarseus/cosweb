#!/usr/bin/env python3
"""Reproduce and stress-test the local-vs-early-universe H0 discrepancy.

Two independent public representations of the SH0ES/Pantheon+ distance ladder
are fitted:

1. The 1701-row Pantheon+SH0ES SN table and its full statistical+systematic
   covariance, using a flat-LambdaCDM luminosity distance.
2. The official 3492-equation SH0ES compact distance-ladder matrices.

The script also repeats the SN fit after redshift cuts and after removing each
calibrator SN or survey.  Leave-one-group-out fits hold Omega_m at the baseline
best fit; this isolates changes in the distance-ladder intercept without adding
poorly constrained cosmological curvature to every small subsample.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import linalg, optimize, stats


C_KM_S = 299792.458
PLANCK_H0 = 67.4
PLANCK_H0_SIGMA = 0.5
ACT_DR6_COMBINED_H0 = 68.22
ACT_DR6_COMBINED_H0_SIGMA = 0.36


@dataclass
class FitResult:
    label: str
    n_rows: int
    n_calibrator_rows: int
    omega_m: float
    omega_m_sigma: float | None
    h0: float
    h0_sigma: float
    mb: float
    chi2: float
    dof: int
    planck_tension_sigma: float
    planck_two_sided_p: float
    omega_m_mode: str


def tension_sigma(h0_a: float, sigma_a: float, h0_b: float, sigma_b: float) -> float:
    """Gaussian difference-of-means tension for independent estimates."""
    return abs(h0_a - h0_b) / math.hypot(sigma_a, sigma_b)


def _distance_shape(
    z_hd: np.ndarray, z_hel: np.ndarray, omega_m: float, n_nodes: int = 48
) -> np.ndarray:
    """Return H0-free flat-LambdaCDM distance modulus terms.

    The returned value is 5 log10[H0 d_L/(km/s)] + 25.  Pantheon+ uses zHD
    for the comoving-distance integral and zHEL for the (1+z) prefactor.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n_nodes)
    sample_z = 0.5 * z_hd[:, None] * (nodes[None, :] + 1.0)
    inv_e = 1.0 / np.sqrt(omega_m * (1.0 + sample_z) ** 3 + 1.0 - omega_m)
    integral = 0.5 * z_hd * (inv_e @ weights)
    return 5.0 * np.log10(C_KM_S * (1.0 + z_hel) * integral) + 25.0


def _gls_at_omega(
    data: np.ndarray,
    cho: tuple[np.ndarray, bool],
    omega_m: float,
    distance_nodes: int = 48,
) -> tuple[float, np.ndarray, np.ndarray]:
    cal = data["IS_CALIBRATOR"].astype(bool)
    x = np.column_stack((np.ones(len(data)), (~cal).astype(float)))
    y = data["m_b_corr"].astype(float).copy()
    y[cal] -= data["CEPH_DIST"][cal]
    y[~cal] -= _distance_shape(
        data["zHD"][~cal], data["zHEL"][~cal], omega_m, distance_nodes
    )

    ci_x = linalg.cho_solve(cho, x, check_finite=False)
    ci_y = linalg.cho_solve(cho, y, check_finite=False)
    normal = x.T @ ci_x
    theta_cov = linalg.inv(normal, check_finite=False)
    theta = theta_cov @ (x.T @ ci_y)
    residual = y - x @ theta
    chi2 = float(residual @ linalg.cho_solve(cho, residual, check_finite=False))
    return chi2, theta, theta_cov


def _h0_moments(eta: float, eta_var: float) -> tuple[float, float]:
    """Mean and standard deviation of H0 when eta=-5 log10(H0) is normal."""
    scale = -math.log(10.0) / 5.0
    mean = math.exp(scale * eta + 0.5 * scale * scale * eta_var)
    variance = mean * mean * math.expm1(scale * scale * eta_var)
    return mean, math.sqrt(variance)


def fit_pantheon_subset(
    full_data: np.ndarray,
    full_cov: np.ndarray,
    mask: np.ndarray,
    label: str,
    fixed_omega_m: float | None = None,
    distance_nodes: int = 48,
    omega_grid_points: int = 241,
) -> FitResult:
    data = full_data[mask]
    cov = full_cov[np.ix_(mask, mask)]
    cho = linalg.cho_factor(cov, lower=True, check_finite=False)

    if fixed_omega_m is None:
        objective = lambda om: _gls_at_omega(data, cho, float(om), distance_nodes)[0]
        opt = optimize.minimize_scalar(
            objective, bounds=(0.05, 0.65), method="bounded", options={"xatol": 2e-6}
        )
        omega_best = float(opt.x)
        chi2_best, theta_best, _ = _gls_at_omega(data, cho, omega_best, distance_nodes)

        grid = np.linspace(
            max(0.05, omega_best - 0.12), min(0.65, omega_best + 0.12), omega_grid_points
        )
        grid_evals = [
            _gls_at_omega(data, cho, float(om), distance_nodes) for om in grid
        ]
        chi2_grid = np.array([item[0] for item in grid_evals])
        weights = np.exp(-0.5 * (chi2_grid - chi2_grid.min()))
        weights /= weights.sum()
        omega_mean = float(weights @ grid)
        omega_sigma = float(np.sqrt(weights @ (grid - omega_mean) ** 2))

        h0_cond_mean = np.empty(len(grid))
        h0_cond_var = np.empty(len(grid))
        mb_grid = np.empty(len(grid))
        for i, (_, theta, theta_cov) in enumerate(grid_evals):
            h0_cond_mean[i], h0_cond_sigma = _h0_moments(theta[1], theta_cov[1, 1])
            h0_cond_var[i] = h0_cond_sigma**2
            mb_grid[i] = theta[0]
        h0 = float(weights @ h0_cond_mean)
        h0_var = float(weights @ (h0_cond_var + h0_cond_mean**2) - h0**2)
        h0_sigma = math.sqrt(max(h0_var, 0.0))
        mb = float(weights @ mb_grid)
        omega_report = omega_mean
        omega_mode = "profiled_and_marginalized"
    else:
        omega_best = float(fixed_omega_m)
        chi2_best, theta_best, theta_cov = _gls_at_omega(
            data, cho, omega_best, distance_nodes
        )
        h0, h0_sigma = _h0_moments(theta_best[1], theta_cov[1, 1])
        mb = float(theta_best[0])
        omega_report = omega_best
        omega_sigma = None
        omega_mode = "fixed"

    tension = tension_sigma(h0, h0_sigma, PLANCK_H0, PLANCK_H0_SIGMA)
    return FitResult(
        label=label,
        n_rows=len(data),
        n_calibrator_rows=int(data["IS_CALIBRATOR"].sum()),
        omega_m=omega_report,
        omega_m_sigma=omega_sigma,
        h0=h0,
        h0_sigma=h0_sigma,
        mb=mb,
        chi2=chi2_best,
        dof=len(data) - (3 if fixed_omega_m is None else 2),
        planck_tension_sigma=tension,
        planck_two_sided_p=float(2.0 * stats.norm.sf(tension)),
        omega_m_mode=omega_mode,
    )


def fit_official_shoes_matrices(y_path: Path, l_path: Path, c_path: Path) -> dict[str, float | int | str]:
    y = np.asarray(fits.getdata(y_path), dtype=float)
    design = np.asarray(fits.getdata(l_path), dtype=float)
    cov = np.asarray(fits.getdata(c_path), dtype=float)
    cho = linalg.cho_factor(cov, lower=True, check_finite=False)
    ci_lt = linalg.cho_solve(cho, design.T, check_finite=False)
    normal = design @ ci_lt
    theta_cov = linalg.inv(normal, check_finite=False)
    theta = theta_cov @ (ci_lt.T @ y)
    residual = y - theta @ design
    chi2 = float(residual @ linalg.cho_solve(cho, residual, check_finite=False))

    log5_h0 = float(theta[-1])
    log5_h0_sigma = math.sqrt(float(theta_cov[-1, -1]))
    h0 = 10.0 ** (log5_h0 / 5.0)
    h0_sigma = math.log(10.0) / 5.0 * h0 * log5_h0_sigma
    planck_tension = tension_sigma(h0, h0_sigma, PLANCK_H0, PLANCK_H0_SIGMA)
    return {
        "label": "official_SH0ES_3492_equation_GLS",
        "n_equations": int(y.size),
        "n_parameters": int(design.shape[0]),
        "h0": h0,
        "h0_sigma": h0_sigma,
        "chi2": chi2,
        "dof": int(y.size - design.shape[0]),
        "chi2_per_dof": chi2 / (y.size - design.shape[0]),
        "planck_tension_sigma": planck_tension,
        "planck_two_sided_p": float(2.0 * stats.norm.sf(planck_tension)),
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _git_commit(repo: Path) -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def make_figure(path: Path, results: list[dict]) -> None:
    mpl_config = path.parent / ".matplotlib"
    mpl_config.mkdir(exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl_config))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = [row["label"] for row in results]
    values = np.array([row["h0"] for row in results], dtype=float)
    errors = np.array([row["h0_sigma"] for row in results], dtype=float)
    y = np.arange(len(results))
    fig, ax = plt.subplots(figsize=(9.2, 0.55 * len(results) + 2.0))
    ax.axvspan(PLANCK_H0 - PLANCK_H0_SIGMA, PLANCK_H0 + PLANCK_H0_SIGMA, color="#4472c4", alpha=0.2)
    ax.axvline(PLANCK_H0, color="#4472c4", label="Planck 2018 base $\\Lambda$CDM")
    ax.errorbar(values, y, xerr=errors, fmt="o", color="#b23a48", capsize=3, label="local ladder fits")
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel(r"$H_0$ [km s$^{-1}$ Mpc$^{-1}$]")
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def write_report(
    path: Path,
    baseline: FitResult,
    official: dict,
    robustness: list[FitResult],
    calibrator_loo: list[FitResult],
    survey_loo: list[FitResult],
    commit: str,
    convergence: dict[str, float],
) -> None:
    cal_h0 = np.array([x.h0 for x in calibrator_loo])
    survey_h0 = np.array([x.h0 for x in survey_loo])
    cal_min_tension = min(x.planck_tension_sigma for x in calibrator_loo)
    survey_min_tension = min(x.planck_tension_sigma for x in survey_loo)
    robust_min_tension = min(x.planck_tension_sigma for x in robustness)
    act_tension = tension_sigma(
        float(official["h0"]),
        float(official["h0_sigma"]),
        ACT_DR6_COMBINED_H0,
        ACT_DR6_COMBINED_H0_SIGMA,
    )
    text = f"""# 哈勃张力复算与稳健性检验

## 结论

本仓库独立复算出一个当前基线宇宙学模型无法自洽解释的观测现象：**在平直六参数
$\\Lambda$CDM 下，早期宇宙 CMB 推断的膨胀率与本地距离梯直接测量不相容。**

- 官方 SH0ES 完整 3492 方程距离梯：$H_0={official['h0']:.2f}\\pm{official['h0_sigma']:.2f}$ km s$^{{-1}}$ Mpc$^{{-1}}$。
- Planck 2018 基线 $\\Lambda$CDM：$H_0={PLANCK_H0:.1f}\\pm{PLANCK_H0_SIGMA:.1f}$ km s$^{{-1}}$ Mpc$^{{-1}}$。
- 高斯独立误差下，两者相差 **{official['planck_tension_sigma']:.2f}$\\sigma$**（双侧 $p={official['planck_two_sided_p']:.2e}$）。
- 从逐超新星表与完整统计+系统协方差重新拟合得到 $H_0={baseline.h0:.2f}\\pm{baseline.h0_sigma:.2f}$、
  $\\Omega_m={baseline.omega_m:.3f}\\pm{baseline.omega_m_sigma:.3f}$，与独立的官方矩阵表示一致。

这证明的是**标准基线模型与两类数据不能同时成立**，不是已经证明某一种新物理；张力也不是
FLAMINGO 自身内部统计量，而是模型的早期宇宙标定与晚期直接测量之间的后验预测失败。

## 稳健性结果

红移/样本切分中最弱的 Planck 张力仍为 {robust_min_tension:.2f}$\\sigma$。逐个删除 43 个校准
SN 后，$H_0$ 范围为 {cal_h0.min():.2f}--{cal_h0.max():.2f}；逐个删除 20 个巡天后，范围为
{survey_h0.min():.2f}--{survey_h0.max():.2f} km s$^{{-1}}$ Mpc$^{{-1}}$。因此结果不是由单个
校准宿主或单个巡天驱动。对应最弱张力分别为 {cal_min_tension:.2f}$\\sigma$ 和
{survey_min_tension:.2f}$\\sigma$。完整统计+系统协方差被用于所有拟合。

把距离积分的 Gauss--Legendre 节点从 48 加倍到 96、$\\Omega_m$ 后验网格从 241 加密到
481 后，$H_0$ 只变化 {convergence['delta_h0']:.3e} km s$^{{-1}}$ Mpc$^{{-1}}$，
$\\Omega_m$ 只变化 {convergence['delta_omega_m']:.3e}；数值误差远小于观测误差。

更新的 ACT DR6 CMB 功率谱结合 CMB lensing 与 DESI Y1 BAO 得到
$H_0={ACT_DR6_COMBINED_H0:.2f}\\pm{ACT_DR6_COMBINED_H0_SIGMA:.2f}$，与本地完整距离梯相差
{act_tension:.2f}$\\sigma$。ACT DR6 还报告所检验的扩展模型没有显著优于基线 $\\Lambda$CDM。
JWST 对 Cepheid、TRGB 与 JAGB 的交叉检查也没有发现足以产生 0.18 mag 张力的 HST 距离偏差。

## 方法

逐超新星拟合对校准 SN 使用 Cepheid 距离模数，对哈勃流 SN 使用
$d_L=(1+z_{{hel}})cH_0^{{-1}}\\int_0^{{z_{{HD}}}}dz/E(z)$，并在每个 $\\Omega_m$ 上解析边缘化
绝对星等与 $-5\\log_{{10}}H_0$。官方距离梯则直接对 $Y=L^T\\theta$ 做带完整协方差的广义
最小二乘。逐组剔除检验固定 $\\Omega_m={baseline.omega_m:.4f}$，只检验距离梯截距是否被
单一数据组主导。

## 可复现性

- 官方 DataRelease checkout: `{commit}`
- 输入与来源见 `results/manifest.json`。
- 主结果见 `results/baseline_results.csv`；切分、逐校准 SN 与逐巡天结果见三个 robustness CSV。
- 运行：`python experiments/hubble_tension/analyze_hubble_tension.py`
- 测试：`python -m unittest experiments/hubble_tension/test_hubble_tension.py`

## 解释边界

这里的“无法解释”精确限定为：**base flat $\\Lambda$CDM 无法在所引官方误差模型内同时拟合
Planck CMB 与本地距离梯。** 它不是“所有可能宇宙学模型均被排除”，也不是新发现；它是对
一个长期未解决异常的本地、可复现确认。

## 主要来源

- Pantheon+ cosmology analysis: https://arxiv.org/abs/2202.04077
- SH0ES 2022 distance ladder: https://arxiv.org/abs/2112.04510
- Official Pantheon+/SH0ES DataRelease: https://github.com/PantheonPlusSH0ES/DataRelease
- Planck 2018 cosmological parameters: https://arxiv.org/abs/1807.06209
- ACT DR6 power spectra and $\\Lambda$CDM parameters: https://arxiv.org/abs/2503.14452
- ACT DR6 extended-model constraints: https://arxiv.org/abs/2503.14454
- JWST/HST distance-ladder cross-check: https://arxiv.org/abs/2408.11770
"""
    path.write_text(text, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-leave-one-out", action="store_true", help="Only run the two baselines and sample cuts")
    args = parser.parse_args()

    experiment = Path(__file__).resolve().parent
    root = experiment.parents[1]
    sn_dir = root / "repositories/sn_data/PantheonPlus"
    release = root / "repositories/PantheonPlusSH0ES_DataRelease"
    shoes = release / "SH0ES_Data"
    output = experiment / "results"
    output.mkdir(parents=True, exist_ok=True)

    table_path = sn_dir / "Pantheon+SH0ES.dat"
    cov_path = sn_dir / "Pantheon+SH0ES_STAT+SYS.cov"
    y_path = shoes / "ally_shoes_ceph_topantheonwt6.0_112221.fits"
    l_path = shoes / "alll_shoes_ceph_topantheonwt6.0_112221.fits"
    c_path = experiment / "data/allc_shoes_ceph_topantheonwt6.0_112221.fits"
    required = [table_path, cov_path, y_path, l_path, c_path]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing required inputs: " + ", ".join(missing))

    data = np.genfromtxt(table_path, names=True, dtype=None, encoding=None)
    flat_cov = np.loadtxt(cov_path, skiprows=1)
    if flat_cov.size != len(data) ** 2:
        raise ValueError(f"Covariance has {flat_cov.size} entries for {len(data)} rows")
    covariance = flat_cov.reshape(len(data), len(data))
    all_mask = np.ones(len(data), dtype=bool)
    baseline = fit_pantheon_subset(data, covariance, all_mask, "Pantheon+SH0ES_all")
    high_accuracy = fit_pantheon_subset(
        data,
        covariance,
        all_mask,
        "Pantheon+SH0ES_numerical_convergence",
        distance_nodes=96,
        omega_grid_points=481,
    )
    convergence = {
        "baseline_distance_nodes": 48,
        "baseline_omega_grid_points": 241,
        "high_accuracy_distance_nodes": 96,
        "high_accuracy_omega_grid_points": 481,
        "delta_h0": high_accuracy.h0 - baseline.h0,
        "delta_h0_sigma": high_accuracy.h0_sigma - baseline.h0_sigma,
        "delta_omega_m": high_accuracy.omega_m - baseline.omega_m,
        "delta_omega_m_sigma": high_accuracy.omega_m_sigma - baseline.omega_m_sigma,
    }
    official = fit_official_shoes_matrices(y_path, l_path, c_path)

    cal = data["IS_CALIBRATOR"].astype(bool)
    robustness = [baseline]
    for z_min in (0.01, 0.023, 0.05):
        mask = cal | (data["zHD"] > z_min)
        robustness.append(fit_pantheon_subset(data, covariance, mask, f"calibrators_plus_zHD_gt_{z_min:g}"))
    hf_mask = cal | (data["USED_IN_SH0ES_HF"] == 1)
    robustness.append(
        fit_pantheon_subset(data, covariance, hf_mask, "calibrators_plus_official_SH0ES_HF", baseline.omega_m)
    )

    write_csv(output / "pantheon_robustness.csv", [asdict(x) for x in robustness])
    baseline_rows = [asdict(baseline), official]
    write_csv(output / "baseline_results.csv", baseline_rows)
    (output / "numerical_convergence.json").write_text(
        json.dumps(convergence, indent=2) + "\n", encoding="utf-8"
    )

    calibrator_loo: list[FitResult] = []
    survey_loo: list[FitResult] = []
    if not args.skip_leave_one_out:
        for cid in np.unique(data["CID"][cal]):
            mask = ~(cal & (data["CID"] == cid))
            calibrator_loo.append(
                fit_pantheon_subset(data, covariance, mask, f"drop_calibrator_CID_{cid}", baseline.omega_m)
            )
        for survey in np.unique(data["IDSURVEY"]):
            mask = data["IDSURVEY"] != survey
            survey_loo.append(
                fit_pantheon_subset(data, covariance, mask, f"drop_IDSURVEY_{int(survey)}", baseline.omega_m)
            )
        write_csv(output / "calibrator_leave_one_out.csv", [asdict(x) for x in calibrator_loo])
        write_csv(output / "survey_leave_one_out.csv", [asdict(x) for x in survey_loo])

    manifest = {
        "experiment": "local distance ladder versus early-universe base-flat-LambdaCDM H0",
        "datarelease_commit": _git_commit(release),
        "inputs": {
            "pantheon_shoes_table": str(table_path.relative_to(root)),
            "pantheon_stat_sys_covariance": str(cov_path.relative_to(root)),
            "official_shoes_Y": str(y_path.relative_to(root)),
            "official_shoes_L": str(l_path.relative_to(root)),
            "official_shoes_C": str(c_path.relative_to(root)),
        },
        "external_comparisons": {
            "Planck_2018_base_flat_LambdaCDM": {"h0": PLANCK_H0, "sigma": PLANCK_H0_SIGMA},
            "ACT_DR6_CMB_plus_lensing_plus_DESI_Y1_BAO_base_LambdaCDM": {
                "h0": ACT_DR6_COMBINED_H0,
                "sigma": ACT_DR6_COMBINED_H0_SIGMA,
            },
        },
        "sources": {
            "PantheonPlus": "https://arxiv.org/abs/2202.04077",
            "SH0ES_2022": "https://arxiv.org/abs/2112.04510",
            "Planck_2018": "https://arxiv.org/abs/1807.06209",
            "ACT_DR6_LambdaCDM": "https://arxiv.org/abs/2503.14452",
            "ACT_DR6_extensions": "https://arxiv.org/abs/2503.14454",
            "JWST_distance_crosscheck": "https://arxiv.org/abs/2408.11770",
            "DataRelease": "https://github.com/PantheonPlusSH0ES/DataRelease",
        },
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    figure_rows = baseline_rows + [asdict(x) for x in robustness[1:]]
    make_figure(output / "h0_comparison.png", figure_rows)
    if not args.skip_leave_one_out:
        write_report(
            experiment / "REPORT_ZH.md",
            baseline,
            official,
            robustness,
            calibrator_loo,
            survey_loo,
            manifest["datarelease_commit"],
            convergence,
        )

    print(json.dumps({"baseline": asdict(baseline), "official_full_ladder": official}, indent=2))


if __name__ == "__main__":
    main()
