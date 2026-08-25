"""ACT primary + low-z + BBN + tau likelihood for the joint Cobaya fit."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from cobaya.likelihood import Likelihood
from scipy import linalg, optimize

from experiments.cosmic_model_revision.triangle_calibration import (
    bao_shape,
    distance_shape_wcdm,
    read_bao,
)


WORKSPACE = Path(__file__).resolve().parents[2]
EXPERIMENT = Path(__file__).resolve().parent
OMEGA_NU = 0.06 / 93.14
BBN_OMEGA_B = 0.02218
BBN_SIGMA = 0.00055
TAU_MEAN = 0.0566
TAU_SIGMA = 0.0058


class JointPrimaryLite(Likelihood):
    """Overlap-safe primary-data objective used with ThreeXTwoACTPlanck."""

    data_file: str | None = None

    def initialize(self) -> None:
        data_path = Path(self.data_file) if self.data_file else (
            EXPERIMENT / "data/v1.0/act_dr6_cmb_lite_ell600_6500.npz"
        )
        with np.load(data_path) as payload:
            self.data_vector = payload["data_vector"]
            self.inverse_covariance = payload["inverse_covariance"]
            self.metadata = [
                {
                    "polarization": str(payload[f"polarization_{index}"]),
                    "indices": payload[f"indices_{index}"],
                    "window_ell": payload[f"window_ell_{index}"],
                    "window": payload[f"window_{index}"],
                }
                for index in range(int(payload["n_blocks"]))
            ]

        sn_path = WORKSPACE / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES.dat"
        covariance_path = (
            WORKSPACE
            / "repositories/sn_data/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov"
        )
        data = np.genfromtxt(sn_path, names=True, dtype=None, encoding=None)
        covariance = np.loadtxt(covariance_path, skiprows=1).reshape(
            len(data), len(data)
        )
        mask = data["IS_CALIBRATOR"] == 0
        self.sn = data[mask]
        self.sn_cho = linalg.cho_factor(
            covariance[np.ix_(mask, mask)], lower=True, check_finite=False
        )
        self.ones = np.ones(len(self.sn))
        self.ci_ones = linalg.cho_solve(
            self.sn_cho, self.ones, check_finite=False
        )
        self.intercept_normal = float(self.ones @ self.ci_ones)

        bao_dir = WORKSPACE / "repositories/bao_data/desi_bao_dr2"
        self.bao_redshifts, self.bao_observed, self.bao_quantities = read_bao(
            bao_dir / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
        )
        self.bao_inverse = linalg.inv(
            np.loadtxt(bao_dir / "desi_gaussian_bao_ALL_GCcomb_cov.txt"),
            check_finite=False,
        )
        self.lowz_reference_minimum = float(
            json.loads(
                (EXPERIMENT / "results/triangle_calibration.json").read_text(
                    encoding="utf-8"
                )
            )["minimum_chi2"]
        )
        self.last_components: dict[str, float] = {}

    def get_requirements(self) -> dict:
        return {
            "Cl": {"tt": 9000, "te": 9000, "ee": 9000},
            "H0": None,
            "omegabh2": None,
            "omegach2": None,
            "tau_reio": None,
            "rs_drag": None,
        }

    def act_chi2(self, spectra: dict[str, np.ndarray]) -> tuple[float, float, float]:
        def objective(nuisance: np.ndarray) -> float:
            amplitude, polarization = nuisance
            prediction = np.zeros_like(self.data_vector)
            for item in self.metadata:
                values = (
                    spectra[item["polarization"]][item["window_ell"]]
                    / amplitude**2
                )
                if "e" in item["polarization"]:
                    values = values / polarization
                if item["polarization"] == "ee":
                    values = values / polarization
                prediction[item["indices"]] = item["window"] @ values
            residual = self.data_vector - prediction
            return float(residual @ self.inverse_covariance @ residual)

        fit = optimize.minimize(
            objective,
            np.asarray([1.0, 1.0]),
            method="Nelder-Mead",
            options={"xatol": 1.0e-9, "fatol": 1.0e-7},
        )
        if not fit.success:
            raise RuntimeError(f"ACT nuisance profile failed: {fit.message}")
        return float(fit.fun), float(fit.x[0]), float(fit.x[1])

    def lowz_chi2(self, omega_m: float, h0_rd: float) -> float:
        y = self.sn["m_b_corr"] - distance_shape_wcdm(
            self.sn["zHD"], self.sn["zHEL"], omega_m
        )
        ci_y = linalg.cho_solve(self.sn_cho, y, check_finite=False)
        intercept = float(self.ones @ ci_y / self.intercept_normal)
        residual = y - intercept
        sn_chi2 = float(
            residual
            @ linalg.cho_solve(self.sn_cho, residual, check_finite=False)
        )
        prediction = (
            bao_shape(omega_m, self.bao_redshifts, self.bao_quantities) / h0_rd
        )
        bao_residual = prediction - self.bao_observed
        bao_chi2 = float(bao_residual @ self.bao_inverse @ bao_residual)
        return sn_chi2 + bao_chi2

    def logp(
        self,
        H0: float,
        omegabh2: float,
        omegach2: float,
        tau_reio: float,
        rs_drag: float,
        _derived=None,
    ) -> float:
        # ACT CMB-lite windows act on D_ell = ell(ell+1)C_ell/(2pi), matching
        # the CLASS ASCII columns used by the independently validated path.
        spectra = self.provider.get_Cl(ell_factor=True, units="FIRASmuK2")
        act, amplitude, polarization = self.act_chi2(spectra)
        rd = float(rs_drag)
        h = H0 / 100.0
        omega_m = (omegabh2 + omegach2 + OMEGA_NU) / h**2
        lowz = self.lowz_chi2(omega_m, H0 * rd) - self.lowz_reference_minimum
        bbn = ((omegabh2 - BBN_OMEGA_B) / BBN_SIGMA) ** 2
        tau = ((tau_reio - TAU_MEAN) / TAU_SIGMA) ** 2
        total = act + lowz + bbn + tau
        self.last_components = {
            "act_primary": act,
            "lowz_delta": lowz,
            "bbn": bbn,
            "tau_prior": tau,
            "total": total,
            "A_act": amplitude,
            "P_act": polarization,
            "Omega_m": omega_m,
            "rd_mpc": rd,
            "H0_rd_km_s": H0 * rd,
        }
        return -0.5 * total
