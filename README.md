# FinancialChebyshev.jl

[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://rcalxrc08.github.io/FinancialChebyshev.jl/)
[![CI](https://github.com/rcalxrc08/FinancialChebyshev.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rcalxrc08/FinancialChebyshev.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/rcalxrc08/FinancialChebyshev.jl/graph/badge.svg)](https://codecov.io/gh/rcalxrc08/FinancialChebyshev.jl)

Chebyshev proxies of slow option pricers, for calibration. Released on rcalxrc08's LocalRegistry; the API can
still change. Documentation: https://rcalxrc08.github.io/FinancialChebyshev.jl/ (theory, guide, measurements).

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/rcalxrc08/LocalRegistry.git")
Pkg.add("FinancialChebyshev")
```

Julia 1.10 or later (CI on the LTS and the latest release).

`ChebyshevProxyMethod` wraps any pricing method of the FinancialMonteCarlo.jl ecosystem: Monte Carlo
(FinancialMonteCarlo.jl, VibratoMonteCarlo.jl), Fourier (FinancialFFT.jl) or closed form. Inside a box of model
parameters and log-moneyness `log(K / F)`, it replaces the inner pricer with a Chebyshev interpolant. The interpolant
is fitted once, offline, and evaluated with the Clenshaw recurrence, so a calibration loop no longer calls the slow
pricer. It works through FinancialMonteCarlo's plans: `init` fits, `solve` prices. The interpolation error decays exponentially in the degree for prices analytic in the parameters.

It pays for slow inner pricers (Monte Carlo: a 12-strike smile in microseconds instead of milliseconds), not for
closed forms or short Fourier sums, which are faster than the proxy. Measurements: the prototype report on
rcalxrc08/FinancialCalibrator.jl#71 (`bench/chebyshev_prototype_report.md`, branch `claude/chebyshev-prototype`).

Reference: M. Gaß, K. Glau, M. Mahlstedt, M. Mair, *Chebyshev interpolation for parametric option pricing*,
Finance and Stochastics 22, 701–731 (2018).

## Usage

```julia
using FinancialChebyshev, FinancialMonteCarlo
using FinancialMonteCarlo: EuropeanOptionSmile, with_parameters

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
model = BlackScholesProcess(0.2)

# The inner pricer: a seeded Monte Carlo (reseed = true, the default), the same random numbers at every node.
mc = MonteCarloConfiguration(100_000, 1; seed = 0)
method = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)); maxdegree = 32)

# Offline: one interpolant per maturity over (σ, log-moneyness), the degrees chosen per dimension. A maturity that is
# not in T is fitted at its first payoff.
plan = init(method, model, und, rate; T = [0.5, 1.0])
plan.structure.reports[2]   # degrees, why each dimension stopped, trailing coefficients, inner calls, validation errors

# Online: other parameters inside the box, another market.
smile = EuropeanOptionSmile(1.0, [80.0, 90.0, 100.0, 110.0, 120.0], [false, false, true, true, true])
solve(with_model(plan, BlackScholesProcess(0.25)), smile)
solve(with_model(plan, BlackScholesProcess(0.25)), EuropeanOption(1.0, 105.0))
solve(with_market(plan, Underlying(104.0, 0.015), ZeroRate(0.03)), smile)   # the same fit

# Gradients in the model parameters (and in the market, through with_market), with ForwardDiff, Zygote, Mooncake or Enzyme.
using ForwardDiff, Zygote
loss(x) = sum(abs2, solve(with_model(plan, with_parameters(model, x)), smile) .- [1.5, 3.9, 8.6, 4.7, 2.4])
ForwardDiff.gradient(loss, [0.25])
Zygote.gradient(loss, [0.25])
```

FinancialCalibrator (0.7) calibrates on the plans: `calibrate(model, und, method, mkt)` with a `ChebyshevProxyMethod` fits
each maturity of the market data once and then never calls the inner pricer.

### Other models: tuple elements and the shift

The dimensions of the proxy are named as in FinancialMonteCarlo's `get_parameters(model)`: any scalar model (Heston,
Merton, Kou, NIG, Bachelier, Variance Gamma, ...), and the shift `α` of a `ShiftedProcess`, whose names are those of its
inner model followed by `α`. An element of a tuple parameter (the volatilities `η` and the weights `λ` of a
`LogNormalMixture`) is a dimension `(name, i)`; its box entry has one `(lower, upper)` per element, `nothing` for the
elements that stay fixed:

```julia
using FinancialClosedForms   # AnalyticMethod
model = ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1)
method = ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), logmoneyness = (-0.5, 0.3)))
plan = init(method, model, und, rate; T = 1.0)
solve(with_model(plan, ShiftedProcess(LogNormalMixture((0.15, 0.27), (0.6,)), 0.17)), smile)
```

The dimensions are the entries of the box, in its order; the keyword `params` of `ChebyshevProxyMethod` picks some of
them, or another order (`params = (:α, (:η, 2))`).

Copulas (matrix parameters) are not supported.

## Behaviour

- **Degrees:** per dimension, doubled from `mindegree` until the trailing coefficients fall below `tol`, or a doubling
  reduces them by less than `plateau` (the noise floor of a Monte Carlo pricer: Chebfun-style chop), or `maxdegree`.
  The default `tol` is the inner Monte Carlo's standard error at the center of the box (median over the strikes);
  `sqrt(eps) * S0` for a method without randomness. The fit reports the floor it reached.
- **Cost:** the log-moneyness nodes are free: one smile call prices all of them (calls and puts, on the same paths)
  at one parameter node, so a fit costs `Π (nᵢ + 1)` inner calls over the parameter dimensions, plus `nvalidation`.
- **Errors reported:** the maximum price error, and the implied volatility error on the points with Black-Scholes vega
  at least `vega_threshold` (default `S0 / 100`), measured against the inner pricer at random parameter points between
  the log-moneyness nodes (`plan.structure.reports`). The large volatility errors sit in the deep in-the-money, low-volatility corner of the box.
- **Monte Carlo:** `ChebyshevProxyMethod` refuses a `MonteCarloConfiguration` with `reseed = false` (`ArgumentError`): without the same
  random numbers at every node the price is noise along the parameters and the proxy is worse than one Monte Carlo
  price. The proxy reproduces its inner pricer, Monte Carlo error included: amortize an accurate inner pricer.
- **Box:** a parameter or a strike outside it throws a `DomainError`. The other parameters of the model (and the
  elements of a tuple parameter that are not dimensions) and the model type (and that of a wrapped model) must be those
  given to `init` (`ArgumentError`).
- **Market:** the interpolants are functions of `log(K / F)`, and for the models whose prices scale with the forward (all
  those with a characteristic exponent, the lognormal mixtures, the shifted models) one fit serves every spot, dividend and
  rate, with exact derivatives. For the others (Bachelier) the market must be the one given to `init` (`ArgumentError`).
- **Smiles:** the parameter dimensions are contracted once, then one 1-D Clenshaw per strike, with its own reverse
  rule (`ChainRulesCore.rrule`); a single option goes through FastChebInterp. `Float32` inputs give `Float32` prices.

CPU only.

## From 0.1 to 0.2

| 0.1 | 0.2 |
|:--|:--|
| `proxy = fit(method, model, und, rate; params, T)` | `plan = init(ChebyshevProxyMethod(inner, box; params), model, und, rate; T)` (`params` defaults to the box) |
| `pricer(model, und, rate, proxy, payoff)` | `solve(with_model(plan, model), payoff)` |
| `proxy.report` | `plan.structure.reports` |
