"""Minimal linear-theory bridge from AxiCLASS/Cobaya to official unWISE.

This is intentionally not a fork of the public likelihood.  It subclasses the
official theory component and replaces only its CAMB-specific background and
linear Weyl--matter cross-spectrum plumbing.  The first science run keeps
``use_linear_theory=True`` and ``use_cleft=False``.
"""

from __future__ import annotations

import numpy as np
from scipy.interpolate import PchipInterpolator

# The upstream initialization checks this module attribute even when CAMB is
# used only for its fixed clustering-redshift calibration, not as the solver.
import cobaya.theories.camb.camb  # noqa: F401
from unWISExLens_lklh.unWISExLensTheory import unWISExLensTheory


SPEED_OF_LIGHT_KM_S = 299792.458


class CosmoFromCLASS:
    """Flat-cosmology subset of ``cosmo_from_camb`` used by unWISE."""

    def __init__(self, background: dict[str, np.ndarray], z_star: float):
        order = np.argsort(background["z"])
        z = np.asarray(background["z"])[order]
        unique = np.concatenate(([True], np.diff(z) > 0))
        z = z[unique]

        hubble = np.asarray(background["H [1/Mpc]"])[order][unique]
        chi = np.asarray(background["comov. dist."])[order][unique]
        self._hubble_of_z = PchipInterpolator(z, hubble, extrapolate=False)
        self._chi_of_z = PchipInterpolator(z, chi, extrapolate=False)
        # At extreme redshift chi approaches the conformal-time asymptote and
        # may repeat at floating-point precision (more often in EDE shooting
        # runs).  Retain the strictly increasing envelope for the inverse.
        increasing_chi = np.concatenate(
            ([True], chi[1:] > np.maximum.accumulate(chi[:-1]))
        )
        self._z_of_chi = PchipInterpolator(
            chi[increasing_chi], z[increasing_chi], extrapolate=False
        )

        today = int(np.argmin(np.abs(np.asarray(background["z"]))))
        rho_m = sum(
            np.asarray(values)[today]
            for name, values in background.items()
            if name in {"(.)rho_b", "(.)rho_cdm"} or name.startswith("(.)rho_ncdm[")
        )
        rho_crit = float(np.asarray(background["(.)rho_crit"])[today])
        self._Omega_m = float(rho_m / rho_crit)
        self._H0 = float(self._hubble_of_z(0.0))
        self._h = self._H0 * SPEED_OF_LIGHT_KM_S / 100.0
        self._z_star = float(z_star)
        self._chi_star = float(self._chi_of_z(self._z_star))

    def H(self, z):
        return self._hubble_of_z(z)

    def chi(self, z):
        return self._chi_of_z(z)

    def z_of_chi(self, chi):
        return self._z_of_chi(chi)

    @staticmethod
    def comoving_angular_diameter_distance(chi):
        return chi

    @property
    def H0(self):
        return self._H0

    @property
    def h(self):
        return self._h

    @property
    def Omega_m(self):
        return self._Omega_m

    @property
    def chi_star(self):
        return self._chi_star

    @property
    def z_star(self):
        return self._z_star

    @property
    def curvature(self):
        return 0.0


class SignedGeometricCrossPower:
    """Exact linear cross-power for two single-mode adiabatic fields."""

    def __init__(self, first, second, sign: float = -1.0):
        self.first = first
        self.second = second
        self.sign = float(sign)
        self.kmin = max(first.kmin, second.kmin)
        self.kmax = min(first.kmax, second.kmax)
        self.zmin = max(first.zmin, second.zmin)
        self.zmax = min(first.zmax, second.zmax)

    def P(self, z, k, grid=None):
        product = self.first.P(z, k, grid=grid) * self.second.P(z, k, grid=grid)
        return self.sign * np.sqrt(np.clip(product, 0.0, None))


class AxiCLASSUnWISETheory(unWISExLensTheory):
    """Official unWISE projection code fed by linear AxiCLASS products."""

    use_linear_theory = True
    use_cleft = False

    def must_provide(self, **requirements):
        requires = super().must_provide(**requirements)
        if not self.use_linear_theory or self.use_cleft:
            raise ValueError(
                "The validated AxiCLASS adapter requires use_linear_theory=true "
                "and use_cleft=false."
            )

        pk_requirement = requires.get("Pk_interpolator")
        if pk_requirement is not None:
            pk_requirement["vars_pairs"] = {
                tuple(pair)
                for pair in pk_requirement["vars_pairs"]
                if tuple(pair) != ("Weyl", "delta_nonu")
            }
        requires.pop("CAMBdata", None)
        requires["CLASS_background"] = None
        requires["z_rec"] = None
        return requires

    def get_pk_interp(self, var_pair=("delta_tot", "delta_tot")):
        if tuple(var_pair) == ("Weyl", "delta_nonu"):
            weyl = super().get_pk_interp(var_pair=("Weyl", "Weyl"))
            matter = super().get_pk_interp(
                var_pair=("delta_nonu", "delta_nonu")
            )
            return SignedGeometricCrossPower(weyl, matter, sign=-1.0)
        return super().get_pk_interp(var_pair=var_pair)

    def calculate(self, state, want_derived=True, **params_values_dict):
        cosmo = CosmoFromCLASS(
            self.provider.get_CLASS_background(),
            self.provider.get_param("z_rec"),
        )
        pk_weyl_weyl = self.get_pk_interp(var_pair=("Weyl", "Weyl"))

        if self._want_kg_gg:
            pk_nonu_nonu = self.get_pk_interp(
                var_pair=("delta_nonu", "delta_nonu")
            )
            pk_weyl_nonu = self.get_pk_interp(
                var_pair=("Weyl", "delta_nonu")
            )
            state["cls"] = self._theory_code.compute_raw_spectra(
                cosmo,
                self._dNdz_list,
                pk_weyl_weyl,
                pk_weyl_nonu,
                pk_nonu_nonu,
                None,
                None,
                None,
            )

        if self._want_clkk:
            state["clkk"] = self._theory_code.compute_clkk(cosmo, pk_weyl_weyl)
