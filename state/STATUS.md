# Status

_What is in flight. Layer 4: rewritten freely; GitHub issues are the source of truth._ Updated: 2027-01-02

## Current focus

The benchmark suite (2027-01-02, D-015): a proxy is timed by its number of parameters, in `Float32` too; the inner method has a row for the fit only.

Documentation redesigned again (2027-01-01, #27, merged): the home page shows a price and says first when the proxy is worth it; the theory as it was. The choices are in `references/docs_design.md`. To check: a calibration on a small box of parameters may say "not converged" after 0 iterations.

Documentation design (2026-12-28, #26, merged): Guides, Theory, Reference; the theory as theorems with proofs that
fold, among them the rate in the volatility (`(sqrt(b) + sqrt(a)) / (sqrt(b) - sqrt(a))` on `[a, b]`), checked against the proxy at build time (`docs/figures.jl`). #21
(the tables of the performance page) is not part of it.

Unreleased (2026-12-28): the functions without a derivative are in one list, `src/constants.jl`, for ChainRules, Enzyme and Mooncake (#23, D-014).

Unreleased (2026-12-28): Julia 1.10 dropped (the author's choice, 2026-12-27): the compat floor is 1.11, CI runs Julia 1.

0.2.2 (2026-12-26, LocalRegistry), on FinancialMonteCarlo 0.13 (its #147, #139): `with_parameters` instead of `set_parameters!`; the helper of that name here is
now `merge_parameters`.

0.2.1 (2026-12-25, LocalRegistry), FinancialMonteCarlo.jl#145 (PR #19): `scales_with_forward` comes from FinancialMonteCarlo 0.12.4, the list of models here is gone.

Benchmarks on AirspeedVelocity.jl (2026-12-24, D-013): the first suite of the package, compared with main in a comment on every pull request, the same
workflow in every package of the author.

0.2.0 (2026-12-23, LocalRegistry, breaking), PR #16: the proxy is a FinancialMonteCarlo plan, `init` and `solve` instead of
`fit` and `pricer` (D-010); one fit serves every market (D-011); Mooncake and Enzyme (D-012). It needs FinancialMonteCarlo
0.12.2, and `calibrate` takes a `ChebyshevProxyMethod` from FinancialCalibrator 0.7.

Released 0.1.0 (2026-12-17), 0.1.1 (2026-12-18, #7: tuple elements `(:η, i)` and the shift `α` of a `ShiftedProcess`
as dimensions, D-009; tests for LogNormalMixture, ShiftedProcess, Heston, Merton, Kou, NIG and Bachelier) and 0.1.2
(2026-12-19: FinancialFFT 0.11 accepted, Codecov uploads with OIDC, #12, #13). Coverage 97.6%.

## Open issues

- #2 local Taylor proxies; #3 Hermite fits; #4 sparse grids and tensor trains beyond 3-4 dimensions; #5 shared
  Clenshaw kernel with FinancialFFT; #11 test audit (public API only; scan posted there).
- The docs site is live from 2026-12-19 (maintainer's choice): theory, guide, the prototype's measurements, API.

## Known problems / open questions

- The default `tol` (median Monte Carlo standard error) stops early for a 1e5-path plain Monte Carlo (degree 8, ~60 bp
  of vol against the inner pricer on the vega ≥ 1 points); a smaller `tol` reaches the plateau. See D-002.
- No CUDA. Multivariate models are not supported (#7 scope).
- A whole tuple parameter (`:η`) is refused: each element is named, `(:η, 1), (:η, 2)`.
- The timings of D-009 and of the documentation are those of 0.1.
- The surface pricer goes through FinancialMonteCarlo's generic loop over the smiles.
