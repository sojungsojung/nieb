"""Primary NIEB fitting interface."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .bayes import (
    base_prior_from_threshold,
    bayes_factor,
    local_fdr,
    log_bayes_factor,
    p_to_z,
    posterior_nonnull,
)
from .calibration import PriorFitResult, fit_network_informed_prior
from .config import NIEBConfig
from .multiple_testing import posterior_fdr_step_up
from .network import NetworkScoreResult, compute_network_scores


@dataclass(slots=True)
class NIEBResult:
    """Tables and diagnostics returned by :func:`fit_nieb`."""

    table: pd.DataFrame
    fit_summary: dict[str, Any]
    neighbor_contributions: pd.DataFrame | None
    prepared_edges: pd.DataFrame

    def write(self, output_dir: str | Path, *, prefix: str = "nieb") -> None:
        """Write result tables and a JSON summary to ``output_dir``."""

        import json

        path = Path(output_dir)
        path.mkdir(parents=True, exist_ok=True)
        self.table.to_csv(path / f"{prefix}_gene_results.tsv", sep="\t", index=False)
        self.prepared_edges.to_csv(
            path / f"{prefix}_prepared_edges.tsv", sep="\t", index=False
        )
        if self.neighbor_contributions is not None:
            self.neighbor_contributions.to_csv(
                path / f"{prefix}_neighbor_contributions.tsv",
                sep="\t",
                index=False,
            )
        with (path / f"{prefix}_fit_summary.json").open("w", encoding="utf-8") as handle:
            json.dump(self.fit_summary, handle, indent=2, sort_keys=True)
            handle.write("\n")


def _prepare_pvalues(pvalues: pd.DataFrame) -> pd.DataFrame:
    required = {"gene", "p_value"}
    missing = required - set(pvalues.columns)
    if missing:
        raise ValueError(f"p-value table is missing required columns: {sorted(missing)}")
    out = pvalues.copy()
    out["gene"] = out["gene"].astype(str).str.strip()
    if (out["gene"] == "").any():
        raise ValueError("gene identifiers must be non-empty")
    if out["gene"].duplicated().any():
        duplicated = out.loc[out["gene"].duplicated(keep=False), "gene"].unique()
        raise ValueError(
            "p-value table contains duplicate genes: " + ", ".join(duplicated[:10])
        )
    out["p_value"] = pd.to_numeric(out["p_value"], errors="raise")
    values = out["p_value"].to_numpy(float)
    if not np.all(np.isfinite(values)) or np.any((values < 0) | (values > 1)):
        raise ValueError("p_value must be finite and lie in [0, 1]")
    return out.reset_index(drop=True)


def _fit_summary(
    config: NIEBConfig,
    prior_fit: PriorFitResult,
    network: NetworkScoreResult,
    *,
    n_genes: int,
    p_bonf: float,
    z_bonf: float,
    log_bf_bonf: float,
    selected_count: int,
    posterior_fdr_count: int,
    posterior_fdr_mean: float,
    bonferroni_count: int,
    addition_count: int,
    loss_count: int,
    phenotype: str | None,
) -> dict[str, Any]:
    summary: dict[str, Any] = {
        "phenotype": phenotype,
        "n_genes": n_genes,
        "p_bonferroni": p_bonf,
        "z_bonferroni": z_bonf,
        "log_bf_bonferroni": log_bf_bonf,
        "pi_base": prior_fit.pi_base,
        "calibrated_total_prior": prior_fit.calibrated_total,
        "alpha": prior_fit.alpha,
        "beta": prior_fit.beta,
        "coarse_best_beta": prior_fit.beta_coarse,
        "network_selected": prior_fit.network_selected,
        "objective_beta0": prior_fit.objective_beta0,
        "objective_best": prior_fit.objective_best,
        "objective_improvement": prior_fit.objective_improvement,
        "bic_penalty": prior_fit.bic_penalty,
        "coarse_grid_size": prior_fit.coarse_grid_size,
        "refined_grid_size": prior_fit.refined_grid_size,
        "primary_prioritized_count": selected_count,
        "posterior_fdr_prioritized_count": posterior_fdr_count,
        "posterior_fdr_selected_mean_lfdr": posterior_fdr_mean,
        "bonferroni_count": bonferroni_count,
        "addition_count": addition_count,
        "loss_count": loss_count,
        "retained_edge_count": int(len(network.prepared_edges)),
        "isolated_gene_count": int(np.sum(network.degree == 0)),
        "missing_correlation_count": network.missing_correlation_count,
        "missing_chromosome_count": network.missing_chromosome_count,
        "config": config.to_dict(),
    }
    return summary


def fit_nieb(
    pvalues: pd.DataFrame,
    edges: pd.DataFrame,
    chromosomes: pd.DataFrame,
    correlations: pd.DataFrame,
    *,
    config: NIEBConfig | None = None,
    phenotype: str | None = None,
    return_all_contributions: bool = False,
) -> NIEBResult:
    """Fit NIEB to one phenotype.

    Parameters
    ----------
    pvalues
        DataFrame with unique ``gene`` and ``p_value`` columns. Additional
        columns are retained in the output.
    edges
        Undirected STRING edge table with ``gene_a``, ``gene_b``, and
        ``combined_score`` (0--1000).
    chromosomes
        Gene-to-chromosome table with ``gene`` and ``chromosome``.
    correlations
        Undirected edge table with ``gene_a``, ``gene_b``, and ``correlation``.
    config
        Numerical parameters. Defaults match the primary manuscript analysis.
    phenotype
        Optional phenotype label copied into the summary and output table.
    return_all_contributions
        Write the full directed neighbor-contribution table. This can be large.
    """

    cfg = config or NIEBConfig()
    cfg.validate()
    data = _prepare_pvalues(pvalues)
    genes = data["gene"].tolist()
    p = data["p_value"].to_numpy(float)

    z = p_to_z(p, floor=cfg.p_value_floor)
    log_bf = log_bayes_factor(z, tau=cfg.tau)
    bf = bayes_factor(z, tau=cfg.tau)

    network = compute_network_scores(
        genes,
        log_bf,
        edges,
        chromosomes,
        correlations,
        score_threshold=cfg.string_score_threshold,
        score_scale=cfg.string_score_scale,
        same_chromosome_baseline=cfg.same_chromosome_baseline,
        strict_correlations=cfg.strict_correlations,
        missing_correlation_value=cfg.missing_correlation_value,
        strict_chromosomes=cfg.strict_chromosomes,
        return_all_contributions=return_all_contributions,
    )
    centered_network_score = network.scores - float(np.mean(network.scores))

    pi_base, p_bonf, z_bonf, log_bf_bonf = base_prior_from_threshold(
        len(data),
        familywise_alpha=cfg.familywise_alpha,
        lfdr_threshold=cfg.lfdr_threshold,
        tau=cfg.tau,
        p_value_floor=cfg.p_value_floor,
    )
    prior_fit = fit_network_informed_prior(
        centered_network_score,
        log_bf,
        pi_base=pi_base,
        config=cfg,
    )

    post = posterior_nonnull(prior_fit.prior, log_bf)
    lfdr = local_fdr(prior_fit.prior, log_bf)
    prioritized = lfdr < cfg.lfdr_threshold
    posterior_fdr_mask, posterior_fdr_k, posterior_fdr_mean = posterior_fdr_step_up(
        lfdr, threshold=cfg.posterior_fdr_threshold
    )
    # Strict inequality, matching the primary analysis.
    bonferroni = p < p_bonf
    additions = prioritized & ~bonferroni
    losses = bonferroni & ~prioritized

    result = data.copy()
    if phenotype is not None and "phenotype" not in result.columns:
        result.insert(0, "phenotype", phenotype)
    result["z_score"] = z
    result["log_bayes_factor"] = log_bf
    result["bayes_factor"] = bf
    result["network_degree"] = network.degree
    result["network_score"] = network.scores
    result["centered_network_score"] = centered_network_score
    result["dominant_neighbor"] = network.dominant_neighbor
    result["dominant_neighbor_contribution"] = network.dominant_contribution
    result["prior_nonnull"] = prior_fit.prior
    result["posterior_nonnull"] = post
    result["lfdr"] = lfdr
    result["prioritized_lfdr"] = prioritized
    result["prioritized_posterior_fdr"] = posterior_fdr_mask
    result["bonferroni_significant"] = bonferroni
    result["nieb_addition"] = additions
    result["nieb_loss"] = losses
    result["network_selected"] = prior_fit.network_selected
    result["alpha"] = prior_fit.alpha
    result["beta"] = prior_fit.beta
    result["p_bonferroni"] = p_bonf

    summary = _fit_summary(
        cfg,
        prior_fit,
        network,
        n_genes=len(data),
        p_bonf=p_bonf,
        z_bonf=z_bonf,
        log_bf_bonf=log_bf_bonf,
        selected_count=int(np.sum(prioritized)),
        posterior_fdr_count=posterior_fdr_k,
        posterior_fdr_mean=posterior_fdr_mean,
        bonferroni_count=int(np.sum(bonferroni)),
        addition_count=int(np.sum(additions)),
        loss_count=int(np.sum(losses)),
        phenotype=phenotype,
    )
    return NIEBResult(
        table=result,
        fit_summary=summary,
        neighbor_contributions=network.contributions,
        prepared_edges=network.prepared_edges,
    )
