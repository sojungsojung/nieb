"""Configuration objects for NIEB.

The defaults reproduce the parameter values stated in the manuscript:

* one-sided half-normal Bayes factor with ``tau = 2``;
* phenotype-wise family-wise level 0.05;
* primary local-FDR cutoff 0.05;
* STRING combined-score threshold 700;
* prior clipping to [1e-5, 0.5];
* beta grid 0--<1 by 0.002 and 1--20 by 0.05;
* 81-point local refinement around the best coarse beta.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any


@dataclass(frozen=True, slots=True)
class NIEBConfig:
    """Numerical and decision parameters for a NIEB fit."""

    tau: float = 2.0
    familywise_alpha: float = 0.05
    lfdr_threshold: float = 0.05
    posterior_fdr_threshold: float = 0.05

    string_score_threshold: float = 700.0
    string_score_scale: float = 1000.0

    prior_min: float = 1e-5
    prior_max: float = 0.5

    beta_low_stop: float = 1.0
    beta_low_step: float = 0.002
    beta_high_stop: float = 20.0
    beta_high_step: float = 0.05
    beta_refine_points: int = 81

    bic_parameter_count: int = 1
    same_chromosome_baseline: bool = True

    p_value_floor: float = 1e-300
    alpha_bracket_start: float = 8.0
    alpha_bracket_max: float = 256.0
    root_xtol: float = 1e-11
    root_rtol: float = 1e-12

    strict_correlations: bool = True
    missing_correlation_value: float = 0.0
    strict_chromosomes: bool = True

    def validate(self) -> None:
        """Raise ``ValueError`` when a configuration is internally invalid."""

        if self.tau <= 0:
            raise ValueError("tau must be positive")
        for name, value in (
            ("familywise_alpha", self.familywise_alpha),
            ("lfdr_threshold", self.lfdr_threshold),
            ("posterior_fdr_threshold", self.posterior_fdr_threshold),
        ):
            if not 0 < value < 1:
                raise ValueError(f"{name} must lie strictly between 0 and 1")
        if not 0 < self.prior_min < self.prior_max < 1:
            raise ValueError("require 0 < prior_min < prior_max < 1")
        if self.string_score_scale <= 0:
            raise ValueError("string_score_scale must be positive")
        if self.beta_low_step <= 0 or self.beta_high_step <= 0:
            raise ValueError("beta grid steps must be positive")
        if self.beta_low_stop <= 0 or self.beta_high_stop < self.beta_low_stop:
            raise ValueError("invalid beta grid bounds")
        if self.beta_refine_points < 3:
            raise ValueError("beta_refine_points must be at least 3")
        if self.bic_parameter_count < 1:
            raise ValueError("bic_parameter_count must be at least 1")
        if self.p_value_floor <= 0 or self.p_value_floor >= 1:
            raise ValueError("p_value_floor must lie strictly between 0 and 1")
        if self.alpha_bracket_start <= 0:
            raise ValueError("alpha_bracket_start must be positive")
        if self.alpha_bracket_max <= self.alpha_bracket_start:
            raise ValueError("alpha_bracket_max must exceed alpha_bracket_start")

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON/YAML-serializable representation."""

        return asdict(self)

    @classmethod
    def from_dict(cls, values: dict[str, Any]) -> "NIEBConfig":
        """Create a configuration from a mapping, rejecting unknown keys."""

        known = set(cls.__dataclass_fields__)  # type: ignore[attr-defined]
        unknown = set(values) - known
        if unknown:
            raise ValueError(f"unknown NIEBConfig keys: {sorted(unknown)}")
        config = cls(**values)
        config.validate()
        return config
