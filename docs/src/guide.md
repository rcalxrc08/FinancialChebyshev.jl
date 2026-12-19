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
proxy = fit(method, model, und, rate; params = (:σ,), T = [0.5, 1.0])
```

The report of each maturity says which degree each dimension reached and why it stopped, the trailing coefficients,
the number of inner calls and the errors measured between the nodes:

```@example guide
proxy.report[2]
```

The proxy is a pricing method: any model of the fitted type whose fitted parameters are inside the box, with the
other parameters, the underlying and the zero rate of the fit.

```@example guide
smile = EuropeanOptionSmile(1.0, [80.0, 90.0, 100.0, 110.0, 120.0], [false, false, true, true, true])
[pricer(BlackScholesProcess(0.25), und, rate, proxy, smile) pricer(BlackScholesProcess(0.25), und, rate, AnalyticMethod(), smile)]
```

## Differentiating

The proxy is generic in the number type: ForwardDiff's dual numbers go through the Clenshaw recurrence, and Zygote
uses the reverse rule of the smile kernel. A calibration loss in the model parameters:

```julia
using ForwardDiff, Zygote
using FinancialMonteCarlo: set_parameters!
quotes = [1.5, 3.9, 8.6, 4.7, 2.4]
loss(x) = sum(abs2, pricer(set_parameters!(model, x), und, rate, proxy, smile) .- quotes)
ForwardDiff.gradient(loss, [0.25])
Zygote.gradient(loss, [0.25])
```

Mooncake and Enzyme have no rules yet.

## Monte Carlo inner pricers

The proxy pays off for slow inner pricers. A Monte Carlo pricer must use the same random numbers at every node: a
`MonteCarloConfiguration` with `reseed = true`, the default (see Theory, "Monte Carlo inner pricers"). The default
tolerance is then the Monte Carlo standard error at the center of the box, and the degrees stop on the plateau of the
coefficients:

```julia
mc = MonteCarloConfiguration(100_000, 1; seed = 0)
method = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)); maxdegree = 32)
proxy = fit(method, model, und, rate; params = (:σ,), T = 1.0)
proxy.report[1].status   # :tol, :plateau or :maxdegree per dimension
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
proxy = fit(method, model, und, rate; params = ((:η, 2), :α), T = 1.0)
pricer(ShiftedProcess(LogNormalMixture((0.15, 0.27), (0.6,)), 0.17), und, rate, proxy, smile)
```

Copulas (matrix parameters) are not supported.

## What the proxy refuses

- A parameter or a strike outside the box: `DomainError`.
- Another model type, other values of the parameters that were not fitted, another underlying or zero rate:
  `ArgumentError`.
- A Monte Carlo inner pricer without a fixed seed (`reseed = false`): `ArgumentError` at `fit`.

`fit` becomes `init` when FinancialMonteCarlo's pricing-plan interface
([FinancialMonteCarlo.jl#94](https://github.com/rcalxrc08/FinancialMonteCarlo.jl/issues/94)) lands.
