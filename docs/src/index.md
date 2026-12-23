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
<a class="fc-btn fc-btn-primary" href="guide/">Get Started <span aria-hidden="true">→</span></a>
<a class="fc-btn" href="theory/">The Theory</a>
<a class="fc-btn" href="https://github.com/rcalxrc08/FinancialChebyshev.jl">View on GitHub</a>
</nav>
<pre class="fc-hero-code"><code><span class="k">method</span> = ChebyshevProxyMethod(mc, (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
<span class="k">plan</span> = init(method, model, und, rate; T = 1.0)  <span class="c"># offline</span>
solve(with_model(plan, model), smile)          <span class="c"># online, μs</span></code></pre>
</div>
</div>
```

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

## Installation

```julia
using Pkg
Pkg.Registry.add(url = "https://github.com/rcalxrc08/LocalRegistry.git")
Pkg.add("FinancialChebyshev")
```

Julia 1.10 or later. The API can still change.

## Where to go next

- [Theory](theory.md): why the interpolation converges exponentially, what a Monte Carlo pricer changes, the
  Clenshaw recurrence and the derivatives.
- [Using the proxy](guide.md): the box, the fit, the report, pricing and differentiating, tuple parameters and shifts.
- [Accuracy and speed](performance.md): the measurements of the prototype.
- [API](api.md).
