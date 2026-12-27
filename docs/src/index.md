```@raw html
<div class="fc-hero">
<div class="fc-hero-text">
<p class="fc-eyebrow">FinancialChebyshev.jl</p>
```

# Chebyshev Proxies of Slow Option Pricers

```@raw html
<p class="fc-lede">Fit a Chebyshev interpolant of a pricer once, over a box of model parameters and log-moneyness, then
price and differentiate it in microseconds inside a calibration loop: a Monte Carlo smile of milliseconds becomes one
of a few microseconds.</p>
<nav class="fc-cta">
<a class="fc-btn fc-btn-primary" href="#Quick-start">Get Started <span aria-hidden="true">→</span></a>
<a class="fc-btn" href="https://github.com/rcalxrc08/FinancialChebyshev.jl">View on GitHub</a>
</nav>
<pre class="fc-hero-code"><code><span class="k">method</span> = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
<span class="k">plan</span> = init(method, model, und, rate; T = 1.0)  <span class="c"># offline</span>
solve(with_model(plan, model), smile)          <span class="c"># online, μs</span></code></pre>
</div>
<figure class="fc-hero-figure">
<img src="assets/figures/convergence-dark.svg" alt="Largest error of the interpolant against its own pricer, by degree, for a closed form and for a Monte Carlo pricer">
<img src="assets/figures/convergence-light.svg" alt="Largest error of the interpolant against its own pricer, by degree, for a closed form and for a Monte Carlo pricer">
<figcaption>Black–Scholes at one year, volatilities from 10% to 50%, computed when this site was built. The error falls exponentially with the degree. A Monte Carlo pricer adds a floor: the kinks of its paths, far below its own error.</figcaption>
</figure>
</div>
```

## Quick start

The package is in a registry of its own, with the packages it works with:

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/rcalxrc08/LocalRegistry.git")
Pkg.add(["FinancialChebyshev", "FinancialMonteCarlo"])
```

A smile priced by Monte Carlo, and its proxy over a box of volatilities and log-moneyness ``\log(K / F)``:

```@example home
using FinancialChebyshev, FinancialMonteCarlo

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
model = BlackScholesProcess(0.2)
smile = EuropeanOptionSmile(1.0, [80.0, 100.0, 120.0], [false, true, true])

mc = MonteCarloConfiguration(100_000, 1; seed = 0)
method = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
plan = init(method, model, und, rate; T = 1.0)   # the fit, once
nothing # hide
```

From here on the pricer is a polynomial. Another volatility of the box, against the Monte Carlo price with the same random numbers:

```@example home
other = BlackScholesProcess(0.27)
[solve(with_model(plan, other), smile) pricer(other, und, rate, mc, smile)]
```

## The mathematics in short

A price that is smooth in the parameters ``\theta`` and in the log-moneyness ``k`` is close to a polynomial. For each maturity the proxy is

```math
p(\theta, k) = \sum_{k_1 = 0}^{n_1} \cdots \sum_{k_d = 0}^{n_d} c_{k_1 \dots k_d}\, T_{k_1}(x_1) \cdots T_{k_d}(x_d), \qquad T_j(\cos\varphi) = \cos(j \varphi),
```

which equals the price at the Chebyshev points of the box, ``x_i`` being the coordinates mapped to ``[-1, 1]``. If the price is analytic in an ellipse of parameter ``\rho > 1`` around the box, the error is ``O(\rho^{-n})``: each unit of
degree divides it by ``\rho``. For Black and Scholes on ``\sigma \in [a, b]`` the parameter is

```math
\rho^* = \frac{\sqrt b + \sqrt a}{\sqrt b - \sqrt a},
```

2.6 on the box above. The derivatives of the polynomial are exact derivatives of the proxy, for the gradients of a calibration. [Chebyshev interpolation of prices](theory.md) has the proofs, what a Monte Carlo pricer changes, and how the
degrees are chosen.

## What it does

`ChebyshevProxyMethod` wraps any pricing method of the
[FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl) ecosystem: Monte Carlo
(FinancialMonteCarlo.jl, [VibratoMonteCarlo.jl](https://github.com/rcalxrc08/VibratoMonteCarlo.jl)), Fourier
([FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl)) or closed form
([FinancialClosedForms.jl](https://github.com/rcalxrc08/FinancialClosedForms.jl)). Inside a box of model parameters and
log-moneyness ``\log(K/F)`` it replaces the inner pricer with a Chebyshev interpolant, following Gaß, Glau, Mahlstedt
and Mair (Finance and Stochastics, 2018):

- **Fit once:** one interpolant per maturity, on a tensor grid of Chebyshev points, the degree of each dimension
  doubled until the trailing coefficients fall below a tolerance or stop decaying (the noise floor of a Monte Carlo
  pricer).
- **Price fast:** a smile is one contraction of the parameter dimensions and one Clenshaw recurrence per strike.
- **Another market, the same fit:** the prices scale with the forward, for every model but Bachelier.
- **Differentiate:** ForwardDiff, Zygote, Mooncake and Enzyme, for the gradients of a calibration loss.
- **Know the error:** the fit reports the degrees, why each stopped, and the price and implied volatility errors
  measured between the nodes.

It pays for slow inner pricers, not for closed forms or short Fourier sums, which are faster than the proxy.

```@raw html
<div class="fc-next">
<a href="guide/"><b>Using the proxy</b><span>The box, the fit and its report, another market, calibrating.</span></a>
<a href="performance/"><b>Accuracy and speed</b><span>When the proxy pays, measured.</span></a>
<a href="theory/"><b>Chebyshev interpolation of prices</b><span>Convergence, Monte Carlo noise, degrees, derivatives.</span></a>
<a href="api/"><b>API reference</b><span>The exported names.</span></a>
</div>
```
