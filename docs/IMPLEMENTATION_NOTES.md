# Implementation notes and numerical safeguards

- **Log scale.** Bayes factors and the mixture objective are evaluated on the
  log scale. This avoids overflow for very small P values and does not change
  the equations.
- **P-value clipping.** P values are clipped to `[1e-300, 1-1e-15]` before the
  normal-score transform. The original value remains in the output table. The
  upper clip is the one that matters at scale. Genes the upstream test did not
  report for a phenotype enter the reference set with `p = 1`, so this value
  sets the smallest log Bayes factor and shifts the network baseline `mu0`.
- **Stable softmax.** The maximum adjusted log Bayes factor is subtracted before
  exponentiation. This leaves the normalized weights unchanged.
- **Fixed-sum feasibility.** A fit stops with a clear error if `n*pi_base` lies
  outside the total allowed by `[prior_min, prior_max]`. This can occur in tiny
  toy datasets; the manuscript-scale analysis is feasible.
- **Ties.** Beta grids are sorted and `numpy.argmax` selects the smallest beta
  among exact objective ties.
- **Missing correlations/chromosomes.** Scientific runs are strict by default.
  A missing-correlation fallback exists only for exploratory use and is recorded
  in the fit summary.
- **Same-chromosome edges.** They remain in the denominator exactly as described
  in the manuscript, but their adjusted neighbor evidence equals `mu0`.
- **Dominant neighbor.** The code ranks neighbors by their additive contribution
  `a_ij*(tilde_b_ij-mu0)`, so the reported contributions sum to `s_i`.
- **Working-model interpretation.** NIEB local FDR and the posterior-FDR step-up
  set are model-based posterior quantities. The code does not label them as
  formal frequentist FDR or FWER control.
- **Beta refinement width.** The 81 refinement points span one local coarse step
  on each side of the best coarse beta, `0.002` below `beta = 1` and `0.05` at or
  above it. The coarse best point is therefore re-evaluated, so refinement can
  only improve the objective.
- **Edge correlations.** They are estimated from the null replicate profiles.
  Edges with fewer than ten pairwise-complete replicates, and edges whose sample
  correlation is not finite, are set to zero, which leaves the edge weight at its
  STRING value. Only positive correlations attenuate an edge.
- **Network randomization.** Degree-preserving double-edge swaps, five accepted
  swaps per retained edge. The confidence-score multiset is permuted over the
  rewired edges, and edge correlations are re-estimated on the rewired pairs from
  the same null replicates.
