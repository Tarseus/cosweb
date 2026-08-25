"""Cobaya CLASS wrapper that exposes the axion-EDE initial angle as a scalar."""

from __future__ import annotations

from cobaya.theories.classy.classy import classy


class AxionEDEClassy(classy):
    """Translate ``theta_i`` into AxiCLASS' two-entry ``scf_parameters``."""

    def set(self, params_values_dict):
        if not self.extra_args["output"]:
            self.extra_args.pop("non_linear", None)
        args = {self.translate_param(p): v for p, v in params_values_dict.items()}
        theta_i = args.pop("theta_i", None)
        if theta_i is not None:
            args["scf_parameters"] = f"{float(theta_i):.16g},0.0"
        args.update(self.extra_args)
        self.log.debug("Setting parameters: %r", args)
        self.classy.set(**args)
