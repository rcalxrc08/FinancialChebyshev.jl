# CONTEXT.md: task routing (Layer 1)

| Task | File | Check after a change |
|:--|:--|:--|
| Settings of the method, the fitted type, the validations (`DomainError`, `ArgumentError`, the Monte Carlo refusal); the parameter keys (`:σ`, `(:η, i)`) read and written through `get_parameters` / `set_parameters!` | `src/method.jl` | testsets "settings", "refusal", "DomainError", "tuple elements and the shift" |
| The smile kernel: contraction, 1-D Clenshaw, derivative coefficients, the `rrule` | `src/clenshaw.jl` | testsets "kernel", "gradients" |
| The adaptive degrees, the node cache, the default `tol`, the validation errors of the report | `src/fit.jl` | testsets "closed form inner", "seeded Monte Carlo", "BS by Monte Carlo", "other models" |
| `pricer` for `EuropeanOption` and `EuropeanOptionSmile` | `src/pricer.jl` | testsets "smile vs points", "gradients", "Float32" |
| Why a structure or rule exists | `references/decisions.md` | |
| What is being worked on | `state/STATUS.md` | |
| The documentation site (theory, guide, measurements, API) | `docs/` (`docs/CONTEXT.md`) | the docs build in `DeployPage.yml` |

The tests need FinancialClosedForms and FinancialFFT (the `CosMethod` inner and reference of Heston, Merton, Kou, NIG) from rcalxrc08/LocalRegistry (`Pkg.Registry.add(url = "https://github.com/rcalxrc08/LocalRegistry.git")`). Run the suite with `julia --project -e 'using Pkg; Pkg.test()'` (about 2 minutes, most of it compilation; 119 tests).

Data flow: `fit(method, model, und, zero_rate; params, T)` → per maturity, parameter nodes (Chebyshev points of the
current degrees, reused across doublings) → one `EuropeanOptionSmile` call per node with calls and puts at every
log-moneyness node → two FastChebInterp interpolants (calls, puts) → `ChebyshevSlice` + report → `FittedChebyshevProxy`
→ `pricer`.
