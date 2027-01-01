# Fit and use a proxy

A proxy has two steps. `init` calls your pricer and fits the polynomial, once. `solve` prices with the polynomial, as often as you like.

The examples use [`AnalyticMethod`](https://rcalxrc08.github.io/FinancialClosedForms.jl/), which has no error of its own, so every difference that you see is the proxy's. In your code put the slow method in its place.

## Choose the box

The box says which parameters can change and between which values. The names are those of `get_parameters`:

```@example guide
using FinancialChebyshev, FinancialMonteCarlo, FinancialClosedForms

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
model = BlackScholesProcess(0.2)
get_parameters(model)
```

`logmoneyness` is always in the box: it is the logarithm of the strike over the forward, here from ``-0.5`` (a strike of 61) to ``0.3`` (136).

```@example guide
box = (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))
method = ChebyshevProxyMethod(AnalyticMethod(), box)
plan = init(method, model, und, rate; T = [0.5, 1.0])
nothing # hide
```

- **Keep the box as small as your problem allows.** A volatility near zero costs the most, see [the rate](theory.md#The-rate-for-Black-and-Scholes)
- **Leave out the parameters that do not change.** They keep the values of the model that you give to `init`
- **Give all the maturities in `T`.** Another maturity works too, and is fitted the first time you ask for it

Outside the box the proxy throws an error and does not extrapolate.

## Price

`with_model` changes the parameters and `solve` gives the prices of an option, a smile or a surface:

```@example guide
strikes = [80.0, 90.0, 100.0, 110.0, 120.0]
smile = EuropeanOptionSmile(1.0, strikes, strikes .>= 100)
other = BlackScholesProcess(0.25)
[solve(with_model(plan, other), smile) pricer(other, und, rate, AnalyticMethod(), smile)]
```

The left column is the proxy, and the right one the formula.

`with_market` changes the spot, the dividend and the rate. The strikes that the box covers move with the forward:

```@example guide
und2, rate2 = Underlying(104.0, 0.015), ZeroRate(0.03)
[solve(with_market(plan, und2, rate2), smile) pricer(model, und2, rate2, AnalyticMethod(), smile)]
```

In Bachelier's model the prices do not scale with the forward, so its proxy works only in the market of `init`.

## Check the error

There is one report for each maturity:

```@example guide
report = plan.structure.reports[2]
(; report.price_error, report.vol_error)
```

```@example guide
(; report.degrees, report.status, report.calls)
```

- **`price_error`** and **`vol_error`**: the largest difference from your pricer at random points, as a price and as an implied volatility. `1e-4` in `vol_error` is one basis point of volatility
- **`status`**: why each degree stopped growing. `:tol` means that the tolerance is reached. `:plateau` means that only the noise of the simulation is left. `:maxdegree` means that the fit is not finished: use a larger `maxdegree` or a smaller box
- **`calls`**: how many times your pricer ran

The error in volatility leaves out the options whose price hardly depends on the volatility. There any small error of a price is a large one in volatility.

For a smaller error give a tolerance, which is an error in price: `ChebyshevProxyMethod(inner, box; tol = 1e-4)`. Without one, a simulation gets its own standard error, and the other methods get ``1.5 \cdot 10^{-8}`` times the spot.

## Use a simulation

The proxy copies its pricer, with the error of the simulation. So use many paths: you pay for them only in the fit.

Each fit point must have the same random numbers, and this is the default of `MonteCarloConfiguration`. With `reseed = false` the package refuses the method, because the proxy would be worse than one simulation ([why](theory.md#Monte-Carlo-inner-pricers)).

```@example guide
simulation = MonteCarloConfiguration(100_000, 1)
noisy = init(ChebyshevProxyMethod(simulation, box; tol = 1e-3), model, und, rate; T = 1.0)
report = noisy.structure.reports[1]
(; report.price_error, report.vol_error)
```

`price_error` is the distance from the simulation, not from the true price.

## Differentiate

Write the prices as a function of the numbers, and use the package that you prefer:

```julia
using ForwardDiff, Zygote
quotes = [1.5, 3.9, 8.6, 4.7, 2.4]
loss(x) = sum(abs2, solve(with_model(plan, with_parameters(model, x)), smile) .- quotes)
ForwardDiff.gradient(loss, [0.25])
Zygote.gradient(loss, [0.25])[1]   # the same
```

The fit is a constant for all the packages. For the delta or the rho, differentiate `with_market(plan, Underlying(S, d), ZeroRate(r))` in the same way.

## Calibrate

[FinancialCalibrator.jl](https://rcalxrc08.github.io/FinancialCalibrator.jl/) takes the method itself. It fits each maturity once, before the optimizer starts:

```julia
using FinancialCalibrator

strikes = [[80.0, 100.0, 120.0], [80.0, 100.0, 120.0]]
surface = EuropeanOptionSurface([0.5, 1.0], strikes, [k .> 100 for k in strikes])
vols = [0.25, 0.22, 0.21, 0.24, 0.22, 0.21]   # the quotes
result = calibrate(BlackScholesProcess(0.2), und, rate, method, surface, vols)
```

The starting parameters must be in the box, and so must every point that the optimizer visits. Leave room around the values that you expect. If the result says "not converged in 0 iterations", the optimizer tried a point outside: use a larger box.

## Change a volatility of a mixture, or a shift

Some models have a list of parameters, such as the volatilities `η` of a mixture. Give one interval for each element, and `nothing` for an element that does not change. A `ShiftedProcess` adds its shift `α`:

```@example guide
mixture = ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1)
box = (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), logmoneyness = (-0.5, 0.3))
plan = init(ChebyshevProxyMethod(AnalyticMethod(), box), mixture, und, rate; T = 1.0)
solve(with_model(plan, ShiftedProcess(LogNormalMixture((0.15, 0.27), (0.6,)), 0.17)), smile)
```

## If you get an error

- **`DomainError`**: a parameter or a strike is outside the box
- **`ArgumentError`**: the model has another type than the one of `init`, or another value of a parameter that is not in the box. In Bachelier's model, also another market
- **`ArgumentError` from `pricer`**: use `init` and `solve`. A fit for one price would cost more than the price
