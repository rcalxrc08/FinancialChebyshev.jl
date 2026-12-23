```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide 02</span> Fit once, price many times</p>
```

# Using the proxy

```@raw html
<p class="fc-page-lede">The box, the fit and its report, pricing and differentiating the proxy, Monte Carlo inner
pricers, and models with tuple parameters or a shift.</p>
</div>
```

## A first proxy

The inner pricer here is FinancialClosedForms' `AnalyticMethod`, so the example runs in a second and every error is
the interpolation's alone. The box names the parameters the proxy may vary (here `σ`, as in
`FinancialMonteCarlo.get_parameters` of the model) and the log-moneyness `log(K / F)`.

```@example guide
using FinancialChebyshev, FinancialMonteCarlo, FinancialClosedForms
using FinancialMonteCarlo: EuropeanOptionSmile

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
model = BlackScholesProcess(0.2)
method = ChebyshevProxyMethod(AnalyticMethod(), (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
plan = init(method, model, und, rate; T = [0.5, 1.0])
nothing # hide
```

`init` fits the maturities in `T`; any other maturity is fitted at its first payoff. The report of each maturity says which degree each dimension reached and why it stopped, the trailing coefficients,
the number of inner calls and the errors measured between the nodes:

```@example guide
plan.structure.reports[2]
```

`solve` prices on the plan, and `with_model` gives it another model of the same type, whose parameters are inside the box
(those that are not dimensions of the proxy stay as they were in `init`):

```@example guide
smile = EuropeanOptionSmile(1.0, [80.0, 90.0, 100.0, 110.0, 120.0], [false, false, true, true, true])
[solve(with_model(plan, BlackScholesProcess(0.25)), smile) pricer(BlackScholesProcess(0.25), und, rate, AnalyticMethod(), smile)]
```

## Another market

The interpolants are functions of ``\log(K / F)``. Where the prices scale with the forward, ``C(K) = S_0 e^{-\int d}\,
c(\log(K / F))``, the same fit serves every spot, dividend and rate: every model of FinancialMonteCarlo with a
characteristic exponent (Black–Scholes, the Lévy processes, Heston), the lognormal mixtures and their shifted versions.

```@example guide
und2, rate2 = Underlying(104.0, 0.015), ZeroRate(0.03)
[solve(with_market(plan, und2, rate2), smile) pricer(model, und2, rate2, AnalyticMethod(), smile)]
```

The box is in log-moneyness, so the strikes that it covers move with the forward. Bachelier's prices do not scale: its
proxy is for the market given to `init`, and any other one throws an `ArgumentError`.

## Differentiating

The proxy is generic in the number type: ForwardDiff's dual numbers go through the Clenshaw recurrence, and Zygote
uses the reverse rule of the smile kernel. Mooncake and Enzyme (reverse and forward, without runtime activity)
differentiate the kernel itself; the fit is a constant for all of them. A calibration loss in the model parameters:

```julia
using ForwardDiff, Zygote
using FinancialMonteCarlo: set_parameters!
quotes = [1.5, 3.9, 8.6, 4.7, 2.4]
loss(x) = sum(abs2, solve(with_model(plan, set_parameters!(model, x)), smile) .- quotes)
ForwardDiff.gradient(loss, [0.25])
Zygote.gradient(loss, [0.25])
```

The derivatives with respect to the spot, the dividend and the rate come from `with_market(plan, Underlying(S0, d),
ZeroRate(r))` in the same way.

## Calibrating

[FinancialCalibrator](https://rcalxrc08.github.io/FinancialCalibrator.jl/) (0.7) prices its loss on a plan, so the method
itself goes in: `calibrate(model, und, ChebyshevProxyMethod(mc, box), mkt)` fits each maturity of the market data once,
before the optimizer starts, and then prices on the interpolants. The starting parameters and every point that the
optimizer visits must be inside the box.

## Monte Carlo inner pricers

The proxy pays off for slow inner pricers. A Monte Carlo pricer must use the same random numbers at every node: a
`MonteCarloConfiguration` with `reseed = true`, the default (see Theory, "Monte Carlo inner pricers"). The default
tolerance is then the Monte Carlo standard error at the center of the box, and the degrees stop on the plateau of the
coefficients:

```julia
mc = MonteCarloConfiguration(100_000, 1; seed = 0)
method = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)); maxdegree = 32)
plan = init(method, model, und, rate; T = 1.0)
plan.structure.reports[1].status   # :tol, :plateau or :maxdegree per dimension
```

The proxy reproduces its inner pricer, Monte Carlo error included: the fit costs ``\prod (n_i + 1)`` inner calls, so an
accurate (slow) inner pricer is affordable.

## Tuple parameters and the shift

A dimension is a key of `get_parameters(model)` naming a scalar, or `(name, i)`, the element `i` of a tuple parameter
(the volatilities `η` and the weights `λ` of a `LogNormalMixture`). The box mirrors the shape of the parameters: one
`(lower, upper)` per element of a tuple, `nothing` for the elements that stay fixed. A `ShiftedProcess` adds its shift
`α` to the parameters of its inner model:

```@example guide
model = ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1)
method = ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), logmoneyness = (-0.5, 0.3)))
plan = init(method, model, und, rate; T = 1.0)
solve(with_model(plan, ShiftedProcess(LogNormalMixture((0.15, 0.27), (0.6,)), 0.17)), smile)
```

The dimensions of the proxy are the entries of the box, in its order. The keyword `params` of `ChebyshevProxyMethod`
picks some of them, or another order: `params = (:α, (:η, 2))`.

Copulas (matrix parameters) are not supported.

## What the proxy refuses

- A parameter or a strike outside the box: `DomainError`.
- Another model type, other values of the parameters that are not dimensions, another market for a model whose prices do
  not scale with the forward: `ArgumentError`.
- A Monte Carlo inner pricer without a fixed seed (`reseed = false`): `ArgumentError` from `ChebyshevProxyMethod`.
- `pricer`, whose fit would serve one call: `ArgumentError`.
