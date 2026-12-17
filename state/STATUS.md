# Status

_What is in flight. Layer 4: rewritten freely; GitHub issues are the source of truth._ Updated: 2026-12-17

## Current focus

#7, branch `claude/issue-7-models`: tuple elements `(:η, i)` and the shift `α` of a `ShiftedProcess` as dimensions
(D-009); tests for LogNormalMixture, ShiftedProcess, Heston, Merton, Kou, NIG (FinancialFFT `CosMethod`) and Bachelier
(seeded Monte Carlo). Suite: 119 passed on Julia 1.12.7 (local). #1 merged (PRs #6, #8).

## Open issues

- #7 (this branch). #2 local Taylor proxies; #3 Hermite fits; #4 sparse grids and tensor trains beyond 3-4 dimensions; #5 shared
  Clenshaw kernel with FinancialFFT.

## Known problems / open questions

- The default `tol` (median Monte Carlo standard error) stops early for a 1e5-path plain Monte Carlo (degree 8, ~60 bp
  of vol against the inner pricer on the vega ≥ 1 points); a smaller `tol` reaches the plateau. See D-002.
- No Mooncake/Enzyme rules; no CUDA. Copulas (matrix parameters) are not supported (#7 scope).
- A whole tuple parameter (`:η`) is refused: each element is named, `(:η, 1), (:η, 2)`.
- The surface pricer goes through FinancialMonteCarlo's generic loop over the smiles.
