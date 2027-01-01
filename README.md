# FinancialChebyshev.jl

[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://rcalxrc08.github.io/FinancialChebyshev.jl/)
[![CI](https://github.com/rcalxrc08/FinancialChebyshev.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/rcalxrc08/FinancialChebyshev.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/rcalxrc08/FinancialChebyshev.jl/graph/badge.svg)](https://codecov.io/gh/rcalxrc08/FinancialChebyshev.jl)

FinancialChebyshev.jl makes a slow option pricer fast. It calls the pricer at a few well-chosen parameters, draws a polynomial through the results, and then uses the polynomial, its *proxy*. A smile that takes milliseconds with a simulation takes microseconds, and you can differentiate it. This is for a calibration, which prices the same options thousands of times with other parameters.

```julia
using FinancialChebyshev, FinancialMonteCarlo

und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
model = MertonProcess(0.15, 0.5, -0.1, 0.1)            # a diffusion with jumps
simulation = MonteCarloConfiguration(100_000, 1)

# the parameters that will change, and the strikes as log(K / F)
box = (σ = (0.1, 0.3), μ_jump = (-0.3, 0.1), logmoneyness = (-0.4, 0.3))
plan = init(ChebyshevProxyMethod(simulation, box), model, und, rate; T = 1.0)   # the simulations run here, once

smile = EuropeanOptionSmile(1.0, [80.0, 100.0, 120.0], [false, true, true])
solve(with_model(plan, MertonProcess(0.22, 0.5, -0.17, 0.1)), smile)            # a polynomial
```

## Install

You need Julia 1.11 or later. The package is in a registry of its own, which you add once:

```julia-repl
pkg> registry add https://github.com/rcalxrc08/LocalRegistry.git
pkg> add FinancialChebyshev FinancialMonteCarlo
```

## What it does

- **Any pricer inside:** a simulation ([FinancialMonteCarlo.jl](https://github.com/rcalxrc08/FinancialMonteCarlo.jl), [VibratoMonteCarlo.jl](https://github.com/rcalxrc08/VibratoMonteCarlo.jl)) or a Fourier method ([FinancialFFT.jl](https://github.com/rcalxrc08/FinancialFFT.jl)), with any model of one asset
- **It measures its own error** after the fit, as a price and as an implied volatility
- **The same fit serves another spot, rate or dividend**, in every model but Bachelier
- **Derivatives** with ForwardDiff, Zygote, Mooncake and Enzyme, and calibration with [FinancialCalibrator.jl](https://github.com/rcalxrc08/FinancialCalibrator.jl)

It prices European options only, on the CPU, with up to three or four parameters that change. It is not worth it for a model with a formula or a short Fourier sum, which are as fast: see [When a proxy is worth it](https://rcalxrc08.github.io/FinancialChebyshev.jl/performance/).

[Fit and use a proxy](https://rcalxrc08.github.io/FinancialChebyshev.jl/guide/) is the guide, and [Chebyshev interpolation of prices](https://rcalxrc08.github.io/FinancialChebyshev.jl/theory/) has the mathematics. The method is that of M. Gaß, K. Glau, M. Mahlstedt and M. Mair, *Chebyshev interpolation for parametric option pricing*, Finance and Stochastics 22, 701–731 (2018).
