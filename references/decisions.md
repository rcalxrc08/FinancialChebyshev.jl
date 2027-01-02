# Decisions

_Design decisions, oldest first. Append; a reversed decision gets a new entry that says "supersedes D-NNN"._
Sources: rcalxrc08/FinancialCalibrator.jl#71 (design and prototype report), rcalxrc08/FinancialChebyshev.jl#1 (choices
added after the report, 2026-12-17), #5.

## D-001 Explicit fit, then a pricing method

- **Decision:** `proxy = fit(ChebyshevProxyMethod(inner, box; ...), model, und, zero_rate; params, T)`, then
  `pricer(model, und, zero_rate, proxy, payoff)`. One interpolant per maturity over the chosen parameters and the
  log-moneyness `log(K / F)`, a full tensor grid through FastChebInterp.
- **Consequences:** the parameters that are not fitted, the underlying and the zero rate are fixed by the fit and
  checked at pricing (`ArgumentError`). `fit` becomes `init` when rcalxrc08/FinancialMonteCarlo.jl#94 lands.
- **Superseded** by D-010 (0.2.0).

## D-002 Adaptive degree per dimension, with a plateau rule (#1, choice 1)

- **Decision:** double the degree of each dimension until its trailing coefficients (largest |c| over its last two
  degrees, calls and puts) fall below `tol`, or a doubling reduces them by less than `plateau` (default 4), or
  `maxdegree`; report the floor. Default `tol`: the inner Monte Carlo's standard error at the center of the box (median
  over the log-moneyness nodes, calls and puts); `sqrt(eps) S0` for a deterministic inner method.
- **Why:** with a fixed seed the coefficients floor at about 1e-5 (σ) and 4e-5 (log-moneyness) at 1e5 paths; a smaller
  `tol` would double forever.
- **Open:** the median is this implementation's choice; the largest standard error (deep in-the-money calls) gave a tol
  that stopped at degree 8.

## D-003 Seeded Monte Carlo is required (#1, choice 2)

- **Decision:** `fit` refuses a `MonteCarloConfiguration` with `reseed = false` (`ArgumentError` saying why).
- **Why:** without a fixed seed the σ coefficients never decay and the proxy is 2-3 times worse than one Monte Carlo price.

## D-004 `tol` is a price tolerance; the vol error is reported on the vega ≥ threshold points (#1, choice 3)

- **Decision:** the report holds the maximum price error and the implied-vol error (via `blsimpv`) on the validation
  points with Black-Scholes vega ≥ `vega_threshold` (default `S0 / 100`), against the inner pricer at `nvalidation`
  random parameter points (fixed seed) and log-moneyness halfway between the nodes.

## D-005 Own smile kernel with its own rrule (#1, choice 4; #5)

- **Decision:** a smile contracts the parameter dimensions once, then a 1-D Clenshaw per strike (×3.6-×7 in the
  prototype); `ChainRulesCore.rrule` from the derivative coefficients. A single option goes through FastChebInterp
  (its own rule). To be merged with FinancialFFT's Clenshaw sums later (#5).

## D-006 Log-moneyness nodes are free; calls and puts both interpolated (#1, choice 5)

- **Decision:** one smile call per parameter node prices every log-moneyness node, calls and puts on the same paths,
  at the largest log-moneyness degree (a lower degree that divides it uses a subset); parameter nodes are cached across
  doublings (nested Chebyshev points). Calls and puts get one interpolant each.
- **Why puts are not from parity:** the inner Monte Carlo's puts differ from its calls minus the exact forward by the
  Monte Carlo error of the forward (0.09-0.26 in price at 2e4 paths in the tests), so a parity put would not reproduce
  the inner pricer.

## D-007 The box check is ours (#1, choice 5)

- **Decision:** `DomainError` from a `@non_differentiable` check before evaluation; FastChebInterp would throw
  `ArgumentError`.

## D-008 Review of PR #6 (2026-12-17)

- **Decision:** parameters through FinancialMonteCarlo's `parameter_names` / `parameter_count` / `get_parameters` /
  `set_parameters!` (the fitted names and their positions in `get_parameters` are type parameters of
  `FittedChebyshevProxy`; models with non-scalar parameters are refused for now). `@inbounds` in the Clenshaw loops,
  the pullback and the node assembly, after size checks. The smile evaluation is one fused broadcast from the strikes to
  unit log-moneyness, then one broadcast of the 1-D Clenshaw; the box check runs in unit coordinates. The closed form of
  the tests is FinancialClosedForms' `AnalyticMethod` (test dependency, from rcalxrc08/LocalRegistry, which CI adds).
- **Why:** owner review on PR #6: no hand-written duplicates of the ecosystem's code, no bounds checks in hot loops.

## D-009 Tuple elements and the shift as dimensions (#7, 2026-12-17)

- **Decision:** a dimension of the proxy is a key of `get_parameters(model)` naming a scalar (`:σ`, and `:α` for a
  `ShiftedProcess`, whose `get_parameters` is flat since FinancialMonteCarlo 0.12) or `(name, i)`, the element `i` of a
  tuple parameter (`(:η, 2)`). The box mirrors the shape of `get_parameters`: `(lower, upper)` for a scalar, one
  `(lower, upper)` or `nothing` per element for a tuple. The nodes are set by `set_parameters!` with the whole
  `get_parameters` NamedTuple, the elements replaced by `Base.setindex`; pricing reads them from `get_parameters`. The
  model check compares the type names recursively through the type parameters that are models (a `ShiftedProcess` of
  Bachelier is not one of Black-Scholes), at compile time (`@generated`); the fixed-parameter check is a `map` over
  the tuples (a loop over a NamedTuple that mixes scalars and tuples allocated 12 times per call).
- **Why:** the box keeps the shape of the model's parameters, so no synthetic names (`η_2`); `params = (:η, 2)` is two
  names and is refused with a message pointing to `((:η, 2),)`. A whole tuple `:η` is refused rather than expanded,
  so that every dimension is explicit in `params` and in the report.
- **Tests:** LogNormalMixture, ShiftedProcess of Black-Scholes and of the mixture against FinancialClosedForms'
  `AnalyticMethod`; Heston, Merton, Kou, NIG with FinancialFFT's `CosMethod(512)` as inner method and reference;
  Bachelier (no Fourier or closed form pricer in the ecosystem) with a seeded Monte Carlo. Copulas stay out of scope.
- **Timing** (12-strike smile, BenchmarkTools median, fresh processes, Julia 1.12.7): BS (σ) 2.05 μs and VG (σ, θ)
  1.2-1.3 μs, unchanged from main; shifted mixture over ((:η, 2), :α) at tol 1e-8 (17×17×33 coefficients) 14-15 μs,
  against 1.25 μs for `AnalyticMethod` itself (a closed form is faster than its proxy, as the README says).

## D-010 The proxy is a FinancialMonteCarlo plan: `init` and `solve` replace `fit` (2026-12-22, 0.2.0)

- **Decision** (owner's choices on rcalxrc08/FinancialMonteCarlo.jl#94): `plan = init(ChebyshevProxyMethod(inner, box; params),
  model, und, zero_rate; T)`, then `solve(with_model(plan, model), payoff)`. Supersedes D-001: `fit` and
  `FittedChebyshevProxy` are removed, no deprecated names. `params` moves to the method (default: every dimension of the
  box, in its order) so that `init` has the arguments of every other method. The maturities of `T` are fitted by `init`,
  another one at its first payoff, under a lock.
- **Why:** a caller that knows only the plans (FinancialCalibrator 0.7) uses the proxy with no code of its own:
  `calibrate(model, und, ChebyshevProxyMethod(...), mkt)`. Its `widen!` before the optimizer fits every maturity.
- **Consequences:** `pricer` with a `ChebyshevProxyMethod` throws (its fit would serve one call). The nodes of the fit are
  priced on one plan of the inner method, so a Fourier inner method builds its grids once; where the inner method takes
  its size from a tolerance (`CosMethod(1e-6)`) the nodes share the grid of the most demanding one, a difference below that
  tolerance. Every other proxy is bit-identical to 0.1.2.

## D-011 One fit serves every market where the prices scale with the forward (2026-12-22, 0.2.0)

- **Decision:** `with_market` keeps the interpolants for the models of `scales_with_forward` (Black-Scholes, Heston,
  Merton, Kou, Variance Gamma, NIG, `LogNormalMixture`, and a `ShiftedProcess` of them): the price is the interpolant at
  log(K / F) of the new market times the ratio of S0 exp(-∫d). In the market of the fit the ratio is one, bit for bit.
  Any other model (Bachelier) keeps the `ArgumentError`. `scales_with_forward` is a function of FinancialMonteCarlo since its
  0.12.4 (its #145), where a new model answers for itself: `true` for a `LevyProcess`, `false` by default.
- **Why:** the interpolant is already a function of log(K / F); the scaling gives the exact derivatives of the
  proxy with respect to the spot and the curves (`calibrated_parameters` with the market, FinancialCalibrator#75).
- **With a Monte Carlo inner method** the price in another market is the one of the paths of the fit, scaled.

## D-012 Mooncake and Enzyme differentiate the kernel (2026-12-22, 0.2.0)

- **Decision:** the fit of a maturity and the validations are constants for the two back-ends (extensions on `EnzymeCore`
  and `Mooncake`, the twins of the `@non_differentiable` marks), `ChebyshevSlice` is an `AbstractPlanStructure` (no
  tangent). The kernel is differentiated as it is. `contract` works on linear indices: with `reshape`, Enzyme asked for
  runtime activity in both modes.
- **Zygote** has a rule for a whole evaluation, `proxy_price` and `proxy_prices` in `src/pricer.jl` (parameters, strikes,
  spot, ∫r and ∫d), on top of the one of the smile kernel (D-005): traced step by step, the scaling of D-011 and the change
  of coordinates made a gradient up to twice as slow as in 0.1.2. Reading the parameters by name (`read_parameters`) and a flat
  market (`market_at`) have rules too: 5 of the 11 μs of the gradient of an option.
- **`ChebyshevFits` is immutable**, its vector of slices behind an atomic field of `FittedSlices`: Mooncake cannot read the
  inner plan from a mutable struct without a tangent. Pricing reads the vector without the lock, which with a `Dict` cost as
  much as an option.

## D-013 (2026-12-24) The benchmarks run with AirspeedVelocity.jl

- **Decision:** `benchmark/benchmarks.jl` defines `SUITE`, and AirspeedVelocity.jl's GitHub action compares it with the default branch on every
  pull request, in one comment. The same layout and the same workflow file in every package of the author. The scripts whose numbers are in the
  docs or in the references stay in `benchmark/`, run by hand.
- **Why:** the packages had five runners of their own, and this one had no benchmark at all. An established library replaces them (the author's choice, 2026-12-24).
- **Consequences:** each version is measured once, in one process, on a shared runner, so a ratio beyond 20% is measured again in
  alternating processes before it is believed (rcalxrc08/FinancialFFT.jl#162). No timings on the pushes to the default branch.
- **Alternatives:** a package of the author with alternating processes (one more repository); identical scripts copied in every package.
- **Status:** active

## D-014 (2026-12-28) One list of the constants for differentiation (#23)

- **Decision:** `CONSTANTS` in `src/constants.jl` names every function without a derivative: the fit of a maturity and the nine validations. The
  `@non_differentiable` marks stay next to the functions, the extensions of Enzyme and Mooncake define their rules in a loop over the list, and a test
  compares the list with the marks and with the rules. No back-end has an exception.
- **Why:** the three rule systems do not read each other's marks, and the extensions had 4 of the 10. The same list as FinancialFFT.jl (its #166)
  and FinancialCalibrator.jl (its #114).
- **Consequences:** the same derivatives, and the same time: the six validations that had no rule run in `init`, outside of what is differentiated, or
  are resolved by the compiler.
- **Status:** active

## D-015 (2027-01-02) The benchmark suite times a proxy by its number of parameters, not by its inner method

- **Decision:** the inner method has a row for the fit only. The smiles and the gradients of the proxy are timed with one parameter and with two, and with two in `Float32` too.
- **Why:** once fitted, a proxy of the same size does the same work whatever it was fitted on: 19 of the 21 rows always moved together on the past pull requests. Nothing measured `Float32`.
- **Status:** active
