"""Phenotype-generation helpers matching the manuscript simulation equations.

These functions do not run SAIGE-GENE+. They generate phenotypes and effect
files from user-supplied controlled-access genotype data; the upstream
association test remains an external step.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import brentq
from scipy.special import expit

FloatArray = NDArray[np.float64]


@dataclass(slots=True)
class SimulatedPhenotype:
    """Simulated binary outcome and the calibrated intercept."""

    phenotype: NDArray[np.int8]
    probability: FloatArray
    intercept: float


@dataclass(slots=True)
class PowerSimulationResult:
    """Power-phenotype result with selected variants and assigned effects."""

    phenotype: NDArray[np.int8]
    probability: FloatArray
    intercept: float
    effects: pd.DataFrame
    rare_variant_score: FloatArray


def calibrate_logistic_intercept(
    offset: ArrayLike,
    prevalence: float,
    *,
    bracket: tuple[float, float] = (-100.0, 100.0),
) -> float:
    """Choose alpha so that ``mean(expit(alpha + offset)) = prevalence``."""

    values = np.asarray(offset, dtype=float)
    if values.ndim != 1 or values.size == 0:
        raise ValueError("offset must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(values)):
        raise ValueError("offset contains non-finite values")
    if not 0 < prevalence < 1:
        raise ValueError("prevalence must lie strictly between 0 and 1")

    def residual(alpha: float) -> float:
        return float(np.mean(expit(alpha + values)) - prevalence)

    lo, hi = bracket
    if residual(lo) > 0 or residual(hi) < 0:
        raise ValueError("intercept bracket does not contain a root")
    return float(brentq(residual, lo, hi, xtol=1e-12, rtol=1e-12))


def simulate_binary_from_offset(
    offset: ArrayLike,
    prevalence: float,
    *,
    seed: int | None = None,
) -> SimulatedPhenotype:
    """Calibrate a logistic intercept and sample a Bernoulli phenotype."""

    values = np.asarray(offset, dtype=float)
    intercept = calibrate_logistic_intercept(values, prevalence)
    probability = expit(intercept + values).astype(np.float64)
    rng = np.random.default_rng(seed)
    phenotype = rng.binomial(1, probability).astype(np.int8)
    return SimulatedPhenotype(
        phenotype=phenotype,
        probability=probability,
        intercept=intercept,
    )


def simulate_null_phenotype(
    x1: ArrayLike,
    x2: ArrayLike,
    polygenic_background: ArrayLike,
    prevalence: float,
    *,
    seed: int | None = None,
) -> SimulatedPhenotype:
    r"""Generate the null model ``alpha0 + X1 + X2 + phi``."""

    a = np.asarray(x1, dtype=float)
    b = np.asarray(x2, dtype=float)
    phi = np.asarray(polygenic_background, dtype=float)
    if a.shape != b.shape or a.shape != phi.shape or a.ndim != 1:
        raise ValueError("x1, x2, and polygenic_background must be matched vectors")
    return simulate_binary_from_offset(a + b + phi, prevalence, seed=seed)


def annotation_multiplier(annotation: object) -> float:
    """Return ``m_v`` from the manuscript."""

    text = str(annotation).strip().lower().replace("_", " ").replace("-", " ")
    if text in {"plof", "predicted loss of function", "loss of function", "lof"}:
        return 2.0
    if text in {"missense", "synonymous"}:
        return 1.0
    raise ValueError(f"unsupported annotation class: {annotation!r}")


def causal_sampling_probability(annotation: object, maf: float) -> float:
    """Return the manuscript's annotation- and MAF-specific sampling rate."""

    text = str(annotation).strip().lower().replace("_", " ").replace("-", " ")
    if text in {"plof", "predicted loss of function", "loss of function", "lof"}:
        probability = 0.20
    elif text == "missense":
        probability = 0.10
    elif text == "synonymous":
        probability = 0.02
    else:
        raise ValueError(f"unsupported annotation class: {annotation!r}")
    if maf <= 5e-5:
        probability *= 3.0
    return min(probability, 1.0)


def sample_causal_variants(
    variants: pd.DataFrame,
    *,
    seed: int | None = None,
) -> pd.DataFrame:
    """Sample causal variants using the manuscript's fixed probabilities.

    Required columns are ``variant``, ``gene``, ``annotation``, and ``maf``.
    """

    required = {"variant", "gene", "annotation", "maf"}
    missing = required - set(variants.columns)
    if missing:
        raise ValueError(f"variant table is missing columns: {sorted(missing)}")
    data = variants.copy()
    data["maf"] = pd.to_numeric(data["maf"], errors="raise")
    if np.any((data["maf"] <= 0) | (data["maf"] > 0.5)):
        raise ValueError("maf must lie in (0, 0.5]")
    data["sampling_probability"] = [
        causal_sampling_probability(annotation, float(maf))
        for annotation, maf in data[["annotation", "maf"]].itertuples(
            index=False, name=None
        )
    ]
    rng = np.random.default_rng(seed)
    data["causal"] = rng.random(len(data)) < data["sampling_probability"].to_numpy(float)
    return data.loc[data["causal"]].reset_index(drop=True)


def assign_effects_to_variance_targets(
    causal_variants: pd.DataFrame,
    variance_targets: pd.DataFrame,
) -> pd.DataFrame:
    r"""Assign ``beta_gv = c_g m_v |log10(MAF_gv)|`` for each causal gene.

    ``c_g`` is chosen so that ``sum 2*MAF*(1-MAF)*beta^2 = V_g``. This is the
    standard allele-frequency variance calculation corresponding to the
    manuscript's stated gene-level linear-predictor variance target.
    """

    required_variants = {"variant", "gene", "annotation", "maf"}
    required_targets = {"gene", "V_g"}
    if not required_variants.issubset(causal_variants.columns):
        raise ValueError("causal_variants lacks required columns")
    if not required_targets.issubset(variance_targets.columns):
        raise ValueError("variance_targets must contain gene and V_g")

    targets = variance_targets.loc[:, ["gene", "V_g"]].copy()
    targets["gene"] = targets["gene"].astype(str)
    targets["V_g"] = pd.to_numeric(targets["V_g"], errors="raise")
    target_map = dict(zip(targets["gene"], targets["V_g"], strict=True))

    rows: list[pd.DataFrame] = []
    for gene, group in causal_variants.groupby("gene", sort=False):
        gene = str(gene)
        if gene not in target_map:
            raise ValueError(f"no variance target supplied for causal gene {gene}")
        target = float(target_map[gene])
        if target <= 0:
            raise ValueError(f"V_g must be positive for {gene}")
        subset = group.copy()
        maf = subset["maf"].to_numpy(float)
        multiplier = np.array(
            [annotation_multiplier(value) for value in subset["annotation"]],
            dtype=float,
        )
        base = multiplier * np.abs(np.log10(maf))
        denominator = float(np.sum(2.0 * maf * (1.0 - maf) * np.square(base)))
        if denominator <= 0:
            raise ValueError(f"cannot scale effects for gene {gene}")
        c_g = float(np.sqrt(target / denominator))
        subset["m_v"] = multiplier
        subset["c_g"] = c_g
        subset["beta"] = c_g * base
        subset["V_g"] = target
        rows.append(subset)
    return pd.concat(rows, ignore_index=True) if rows else causal_variants.copy()


def simulate_power_phenotype(
    genotypes: pd.DataFrame,
    effects: pd.DataFrame,
    x1: ArrayLike,
    x2: ArrayLike,
    polygenic_background: ArrayLike,
    prevalence: float = 0.10,
    *,
    seed: int | None = None,
) -> PowerSimulationResult:
    """Generate a power phenotype from a participant-by-variant genotype matrix."""

    required = {"variant", "beta"}
    if not required.issubset(effects.columns):
        raise ValueError("effects must contain variant and beta columns")
    variants = effects["variant"].astype(str).tolist()
    missing = [variant for variant in variants if variant not in genotypes.columns]
    if missing:
        raise ValueError(f"genotype matrix is missing variants: {missing[:10]}")
    beta = effects["beta"].to_numpy(float)
    genotype_matrix = genotypes.loc[:, variants].to_numpy(float)
    if not np.all(np.isfinite(genotype_matrix)):
        raise ValueError("genotype matrix contains non-finite values")
    rare_score = genotype_matrix @ beta

    a = np.asarray(x1, dtype=float)
    b = np.asarray(x2, dtype=float)
    phi = np.asarray(polygenic_background, dtype=float)
    if a.shape != b.shape or a.shape != phi.shape or a.shape != rare_score.shape:
        raise ValueError("covariates, background, and genotypes must share participant rows")
    simulated = simulate_binary_from_offset(
        a + b + phi + rare_score,
        prevalence,
        seed=seed,
    )
    return PowerSimulationResult(
        phenotype=simulated.phenotype,
        probability=simulated.probability,
        intercept=simulated.intercept,
        effects=effects.copy(),
        rare_variant_score=rare_score.astype(np.float64),
    )
