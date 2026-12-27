# CLAUDE.md

FinancialChebyshev.jl replaces a slow option pricer of the FinancialMonteCarlo ecosystem, inside a box of model
parameters and log-moneyness, by a tensor Chebyshev interpolant fitted once (`init`) and evaluated with the Clenshaw
recurrence. The fitted proxy is a FinancialMonteCarlo plan: `solve(with_model(plan, model), payoff)`. Design: rcalxrc08/FinancialCalibrator.jl#71 and its prototype report, issues #1-#5 of this repository; why
things are the way they are: `references/decisions.md`.

This workspace follows the Interpretable Context Methodology (layered context): load only what the task needs.

| Layer | Where | What |
|:--|:--|:--|
| 0 | this file | identity, map, rules that hold everywhere |
| 1 | `CONTEXT.md` | which file a task belongs to, what to check after a change |
| 3 | `references/decisions.md` | the design decisions, with their evidence |
| 4 | `state/STATUS.md` | what is in flight, open issues, known problems |

Startup: read `state/STATUS.md`, then route the task through `CONTEXT.md`.

Map: `src/FinancialChebyshev.jl` includes `method.jl` (types, validations) → `clenshaw.jl` (smile kernel and its rule)
→ `fit.jl` (`init`, adaptive fit, validation) → `pricer.jl` (`plan_price`, behind `solve`) → `constants.jl` (what has no derivative, one list for ChainRules, Enzyme and Mooncake, whose rules `ext/` defines from it); `test/runtests.jl` the suite; `benchmark/` the benchmarks compared on every pull request (`benchmark/CONTEXT.md`);
`.github/workflows/CI.yml` (Julia 1, the latest release).

Rules for every change:

- CPU only. Generic floating point type: no `::Float64` nor Float64 literals on the pricing path; `Float32` must work.
- Validations are named functions marked `ChainRulesCore.@non_differentiable` and listed in `CONSTANTS` (D-014), called directly; throw `DomainError` /
  `ArgumentError`, never `@assert`.
- Model parameters through FinancialMonteCarlo's `parameter_names`, `parameter_count`, `get_parameters`,
  `with_parameters`, never `getfield` by hand; nothing that duplicates FinancialMonteCarlo, FinancialToolbox or
  FinancialClosedForms. Tests take the closed form from FinancialClosedForms' `AnalyticMethod` (LocalRegistry).
- `@inbounds` in the hot loops, where the indices are provably in range, after an explicit size check.
- Black-Scholes through FinancialToolbox (`blsprice`, `blsimpv`, `blsvega`), never hand-written formulas; `@muladd`
  for every `a * b + c`; no Unicode in new function names.
- No package that differentiates is a hard dependency (ForwardDiff, Zygote are test dependencies only;
  EnzymeCore and Mooncake weak ones, for `ext/`).
- Format with `.JuliaFormatter.toml` (JuliaFormatter 1); update `CONTEXT.md`, `references/decisions.md` and
  `state/STATUS.md` with the change that makes them stale.
