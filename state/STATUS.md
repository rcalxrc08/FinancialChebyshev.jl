# Status

_What is in flight. Layer 4: rewritten freely; GitHub issues are the source of truth._ Updated: 2026-12-17

## Current focus

#1, first version, branch `claude/first-version`: `ChebyshevProxyMethod`, `fit`, `pricer` for `EuropeanOption` and
`EuropeanOptionSmile`, ForwardDiff and Zygote, `Float32`. Suite: 74 passed on Julia 1.12.7 (local), CI on 1.10-1.12. Review of PR #6 applied (D-008).

## Open issues

- #2 local Taylor proxies; #3 Hermite fits; #4 sparse grids and tensor trains beyond 3-4 dimensions; #5 shared
  Clenshaw kernel with FinancialFFT.

## Known problems / open questions

- The default `tol` (median Monte Carlo standard error) stops early for a 1e5-path plain Monte Carlo (degree 8, ~60 bp
  of vol against the inner pricer on the vega ≥ 1 points); a smaller `tol` reaches the plateau. See D-002.
- No Mooncake/Enzyme rules; no CUDA.
- The surface pricer goes through FinancialMonteCarlo's generic loop over the smiles.
