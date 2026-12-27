# CONTEXT.md: task routing (Layer 1)

| Task | File | Check after a change |
|:--|:--|:--|
| Settings of the method, what the plan keeps (`ChebyshevFits`), the models whose prices do not scale with the forward (`scales_with_forward`, of FinancialMonteCarlo), the validations (`DomainError`, `ArgumentError`, the Monte Carlo refusal); the parameter keys (`:σ`, `(:η, i)`) read and written through `get_parameters` / `with_parameters` | `src/method.jl` | testsets "settings", "refusal", "DomainError", "tuple elements and the shift" |
| The smile kernel: contraction, 1-D Clenshaw, derivative coefficients, the `rrule` | `src/clenshaw.jl` | testsets "kernel", "gradients" |
| `init`, the fit of a maturity (`fitted_slice`), the adaptive degrees, the node cache, the default `tol`, the validation errors of the report | `src/fit.jl` | testsets "init", "closed form inner", "seeded Monte Carlo", "BS by Monte Carlo", "other models" |
| `plan_price` (behind `solve`) for `EuropeanOption` and `EuropeanOptionSmile`, the scaling to another market, the `rrule`s of an evaluation | `src/pricer.jl` | testsets "another market", "smile vs points", "gradients", "Float32" |
| A function without a derivative: its `@non_differentiable` mark next to it and its line in `CONSTANTS`, from which the extensions of Enzyme and Mooncake define their rules (D-014) | `src/constants.jl`, `ext/FinancialChebyshevEnzymeCoreExt.jl`, `ext/FinancialChebyshevMooncakeExt.jl` | testsets "Constants for differentiation", "Mooncake and Enzyme" |
| Timings, the suite compared on every pull request | `benchmark/` (`benchmark/CONTEXT.md`) | the comment of the pull request |
| Why a structure or rule exists | `references/decisions.md` | |
| What is being worked on | `state/STATUS.md` | |
| The documentation site (theory, guide, measurements, API) | `docs/` (`docs/CONTEXT.md`) | the docs build in `DeployPage.yml` |

The tests need FinancialClosedForms and FinancialFFT (the `CosMethod` inner and reference of Heston, Merton, Kou, NIG) from rcalxrc08/LocalRegistry (`Pkg.Registry.add(url = "https://github.com/rcalxrc08/LocalRegistry.git")`). Run the suite with `julia --project -e 'using Pkg; Pkg.test()'` (about 6 minutes, most of it compilation, 4 of them for Mooncake and Enzyme).

Data flow: `init(method, model, und, zero_rate; T)` → the plan of the inner method + an empty `ChebyshevFits` → per
maturity (those of `T`, the others at their first payoff), parameter nodes (Chebyshev points of the current degrees,
reused across doublings) → one `EuropeanOptionSmile` per node on the inner plan with calls and puts at every
log-moneyness node → two FastChebInterp interpolants (calls, puts) → `ChebyshevSlice` + report, kept in the plan →
`solve(with_model(plan, model), payoff)`, scaled to the market of the plan.
