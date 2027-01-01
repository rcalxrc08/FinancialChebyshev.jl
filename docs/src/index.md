```@raw html
<div class="fc-hero fc-hero-wide">
<div class="fc-hero-text">
```

# Make a slow option pricer fast

```@raw html
<p class="fc-lede">A calibration prices the same options thousands of times, each time with other parameters. FinancialChebyshev.jl prices them at a few well-chosen parameters, draws a polynomial through the results, and then uses the polynomial. A smile that takes milliseconds with a simulation takes microseconds, and you can differentiate it.</p>
<nav class="fc-cta" aria-label="Start here">
<a class="fc-btn fc-btn-primary" href="guide/">Fit your first proxy</a>
<a class="fc-btn" href="https://github.com/rcalxrc08/FinancialChebyshev.jl">View the source on GitHub</a>
</nav>
</div>
<div class="fc-pair">
<div class="fc-pair-code">
```

```@example home
using FinancialChebyshev, FinancialMonteCarlo

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)

# diffusion, jumps in a year, their mean and deviation
model = MertonProcess(0.15, 0.5, -0.1, 0.1)
simulation = MonteCarloConfiguration(100_000, 1)

# the parameters that will change, and the strikes
box = (σ = (0.1, 0.3), μ_jump = (-0.3, 0.1),
       logmoneyness = (-0.4, 0.3))
method = ChebyshevProxyMethod(simulation, box)

# the simulations run here, once
plan = init(method, model, und, rate; T = 1.0)

# from here on, a price is a polynomial
strikes = collect(70.0:130.0)
smile = EuropeanOptionSmile(1.0, strikes, strikes .> 100)
mean_jumps = (-0.25, -0.1, 0.05)
prices = map(mean_jumps) do μ
    jumps = MertonProcess(0.15, 0.5, μ, 0.1)
    solve(with_model(plan, jumps), smile)
end
map(first, prices)   # those of the strike 70
```

```@raw html
</div>
<figure class="fc-pair-figure">
<img src="assets/figures/hero-dark.svg" width="960" height="720" alt="Three smiles of implied volatility for three mean jumps: the lines of the proxy pass through the dots of the simulation.">
<img src="assets/figures/hero-light.svg" width="960" height="720" alt="Three smiles of implied volatility for three mean jumps: the lines of the proxy pass through the dots of the simulation.">
<figcaption>One fit, three sets of parameters, as implied volatilities. The lines are the proxy. The dots are the simulation, run again for each set of parameters.</figcaption>
</figure>
</div>
</div>
```

The code on this page runs each time the site is built, and the picture shows its result.

## Install

You need Julia 1.11 or later. The package is in a registry of its own, which you add once. Type `]` in the Julia prompt, then:

```julia-repl
pkg> registry add https://github.com/rcalxrc08/LocalRegistry.git
pkg> add FinancialChebyshev FinancialMonteCarlo
```

## What it does

### It wraps the method that you use

Any method of `pricer` can be inside: a simulation of [FinancialMonteCarlo.jl](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/) or [VibratoMonteCarlo.jl](https://rcalxrc08.github.io/VibratoMonteCarlo.jl/), or a Fourier method of [FinancialFFT.jl](https://rcalxrc08.github.io/FinancialFFT.jl/). The model can be any with one asset. Here are the proxy and the simulation for parameters that the fit has not seen:

```@example home
other = MertonProcess(0.22, 0.5, -0.17, 0.1)
three = EuropeanOptionSmile(1.0, [80.0, 100.0, 120.0], [false, true, true])
[solve(with_model(plan, other), three) pricer(other, und, rate, simulation, three)]
```

### It measures its own error

After the fit, the proxy is compared with your method at random parameters. The largest difference is in the report, as a price and as an implied volatility:

```@example home
report = plan.structure.reports[1]
(; report.price_error, report.vol_error)
```

### The same fit serves another day

Another spot, rate or dividend needs no new fit, in every model but Bachelier:

```@example home
tomorrow = with_market(plan, Underlying(104.0, 0.01), ZeroRate(0.03))
solve(with_model(tomorrow, other), three)
```

### You can differentiate it

The derivative of a polynomial is exact and has no noise. ForwardDiff, Zygote, Mooncake and Enzyme work, and [FinancialCalibrator.jl](https://rcalxrc08.github.io/FinancialCalibrator.jl/) takes the proxy as its method. See [Differentiate](guide.md#Differentiate) and [Calibrate](guide.md#Calibrate).

## Is it for you?

It is, if you price European options again and again with one to three parameters that change, and each price takes a millisecond or more.

It is not worth it for:

- **Models with a formula, or a short Fourier sum**: they are as fast as the proxy. See [When a proxy is worth it](performance.md)
- **A few prices**: the fit alone needs tens of them
- **Many parameters**: the number of prices for the fit multiplies with each one. Four is the practical limit
- **Other contracts**: barriers, Asian and American options cannot be used
- **A GPU**: it runs on the CPU only, but the simulation inside can use one

## Where to go next

- To fit, read the report, differentiate and calibrate: [Fit and use a proxy](guide.md)
- To know what you gain and how small the error is: [When a proxy is worth it](performance.md)
- To know why a polynomial is enough: [Chebyshev interpolation of prices](theory.md)
