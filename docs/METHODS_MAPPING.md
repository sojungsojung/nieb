# Mapping from the manuscript to the implementation

This document identifies where each submitted NIEB step is implemented.

## 1. P value to normal score

For gene `i`,

```text
z_i = Phi^{-1}(1 - p_i)
```

Implementation: `nieb.bayes.p_to_z`.

Exact zero P values caused by upstream numerical underflow are clipped to the
configurable `p_value_floor` before transformation.

## 2. One-sided half-normal Bayes factor

```text
BF_i = 2 (1 + v)^(-1/2) exp(z_i^2 r / 2) Phi(z_i sqrt(r))
v = tau^2
r = v / (1 + v)
```

Implementation: `nieb.bayes.log_bayes_factor` and
`nieb.bayes.bayes_factor`. The primary default is `tau=2`. Internal fitting uses
log Bayes factors to avoid overflow.

## 3. STRING edge filtering and null-correlation attenuation

Retained edges have combined STRING score at least 700. The rescaled confidence
is `A_ij = combined_score / 1000`, and

```text
w_ij = A_ij {1 - max(r_ij, 0)}.
```

Implementation: `nieb.network.prepare_edges` and
`nieb.network.compute_network_scores`.

## 4. Neighbor evidence and same-chromosome rule

Let `b_i = log BF_i` and `mu0 = mean_i b_i`. For a neighbor `j` of gene `i`,

```text
tilde_b_ij = mu0 + w_ij (b_j - mu0), if chr(i) != chr(j)
tilde_b_ij = mu0,                         if chr(i) == chr(j).
```

Same-chromosome neighbors stay in the softmax denominator but contribute zero
to the centered score.

## 5. Softmax-weighted neighborhood score

```text
a_ij = exp(tilde_b_ij) / sum_{k in N(i)} exp(tilde_b_ik)
s_i  = sum_{j in N(i)} a_ij tilde_b_ij - mu0.
```

Genes without retained neighbors receive `s_i=0`. The reported per-neighbor
contribution is `a_ij (tilde_b_ij - mu0)`, which sums exactly to `s_i`.

## 6. Network-informed prior and fixed-sum calibration

The score is centered, `x_i = s_i - mean(s)`, and

```text
pi_1i(alpha, beta) = clip(sigmoid(alpha + beta x_i), 1e-5, 0.5).
```

At the Bonferroni threshold `p_Bonf = familywise_alpha / n`, `pi_base` is chosen
so the local FDR is the configured cutoff (0.05 in the primary analysis):

```text
pi_base = (1 - q) / {(1 - q) + q BF_Bonf}
M_cal   = n pi_base.
```

For every fixed beta, alpha is solved with Brent's method so that
`sum_i pi_1i = M_cal`.

Implementation: `nieb.bayes.base_prior_from_threshold` and
`nieb.calibration.solve_alpha`.

## 7. Beta search and BIC-like selection

The coarse grid is:

- `0 <= beta < 1` in increments of `0.002`;
- `1 <= beta <= 20` in increments of `0.05`.

The implementation then evaluates 81 equally spaced values spanning one local
coarse step on each side of the best coarse point.

The working objective is

```text
ell(beta) = sum_i log{1 - pi_1i + pi_1i BF_i}.
```

The network term is retained only if

```text
ell(beta_hat) - ell(0) > 0.5 log(n).
```

Otherwise beta is set to zero and every gene receives `pi_base`.

Implementation: `nieb.calibration.fit_network_informed_prior`.

## 8. Local FDR and posterior-FDR step-up

```text
posterior_nonnull_i = pi_1i BF_i / {(1-pi_1i) + pi_1i BF_i}
lfdr_i              = (1-pi_1i) / {(1-pi_1i) + pi_1i BF_i}.
```

The primary rule is `lfdr_i < 0.05`. The secondary step-up rule selects the
largest top-K set whose mean local FDR is at most 0.05.

Implementation: `nieb.bayes.local_fdr`, `nieb.core.fit_nieb`, and
`nieb.multiple_testing.posterior_fdr_step_up`.

## 9. Network randomization

`nieb.rewiring.rewire_edge_table` uses degree-preserving double-edge swaps,
prevents self-links and duplicate links through the simple graph, and randomly
permutes the original confidence-score multiset over rewired edges. The add-one
P value is implemented in `empirical_randomization_p_value`.

## 10. External support and phenotype-label permutation

The six thresholds are implemented in `nieb.external_support`. Manual disease-
concept harmonization remains an input. `nieb.permutation` shuffles phenotype
labels across the 52 fixed gene entries, preserving phenotype counts and gene
multiplicity, and applies the add-one empirical P value.
