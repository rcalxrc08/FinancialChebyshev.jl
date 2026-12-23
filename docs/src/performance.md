```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Guide 03</span> When the proxy pays off</p>
```

# Accuracy and speed

```@raw html
<p class="fc-page-lede">Measured on the prototype that preceded the package: the convergence of the interpolation, the
effect of a Monte Carlo inner pricer with and without common random numbers, and the speed-up on a smile.</p>
</div>
```

The numbers come from the feasibility study of
[FinancialCalibrator.jl#71](https://github.com/rcalxrc08/FinancialCalibrator.jl/issues/71) (2026-12-17, CPU, one
thread; `bench/chebyshev_prototype_report.md` on its branch `claude/chebyshev-prototype`). Setting: Black–Scholes,
``T = 1``, ``S_0 = 100``, ``r = 0.02``, ``d = 0.01``, the box ``\sigma \in [0.1, 0.5]``,
``\log(K/F) \in [-0.5, 0.3]``, degree ``n`` in both dimensions. Errors are maxima over 2500 random points of the box;
volatility errors in basis points on the points with Black–Scholes vega at least 1. Times are BenchmarkTools minima for a
smile of 12 strikes.

## The interpolation alone (closed-form inner pricer)

The inner smile takes 0.52 μs.

| ``n`` | inner calls | max price error | max vol error (bp) | trailing coefficient (``\sigma`` / ``k``) | smile |
|--:|--:|--:|--:|--:|--:|
| 8 | 9 | 5.2e-2 | 102 | 1.3e-3 / 3.1e-2 | 0.51 μs |
| 12 | 13 | 1.4e-3 | 3.2 | 3.0e-5 / 9.9e-4 | 0.89 μs |
| 16 | 17 | 2.4e-5 | 0.14 | 5.7e-7 / 2.3e-5 | 1.63 μs |
| 24 | 25 | 1.8e-8 | 0.00 | 9.5e-10 / 2.1e-8 | 3.69 μs |
| 32 | 33 | 2.1e-12 | 0.00 | 1.1e-12 / 5.8e-12 | 7.32 μs |

Exponential convergence, as the theory predicts, and the trailing coefficient tracks the error within a factor 1 to 3.
Against a closed form the proxy is slower than the pricer it replaces: it pays only for slow inner pricers.

## A Monte Carlo inner pricer, the same random numbers at every node

The inner smile (``10^5`` paths) takes 1.96 ms.

| ``n`` | inner calls | fit time | vol error vs the same-seed pricer (bp) | vol error vs the closed form (bp) | smile (speed-up) |
|--:|--:|--:|--:|--:|--:|
| 8 | 9 | 0.04 s | 89 | 72 | 0.51 μs (×3800) |
| 16 | 17 | 0.16 s | 4.4 | 71 | 1.63 μs (×1200) |
| 24 | 25 | 0.20 s | 1.2 | 72 | 3.69 μs (×530) |
| 32 | 33 | 0.39 s | 0.43 | 71 | 7.33 μs (×270) |

The error against the closed form is flat from ``n = 8``: it is the error of the ``10^5``-path Monte Carlo pricer
itself, which the proxy reproduces. The interpolation error, against the same-seed pricer, keeps falling.

## Without common random numbers

With new random numbers at every node the ``\sigma`` coefficients stop decaying at about ``10^{-2}`` from degree 8: the
price is white noise along ``\sigma``. The proxy is then 2 to 3 times worse than a single Monte Carlo price (price
errors 0.2–0.3 against 0.106), which is why `ChebyshevProxyMethod` refuses such a configuration.

| coefficient at degree | 0 | 8 | 16 | 24 | 32 |
|:--|--:|--:|--:|--:|--:|
| closed form, ``\sigma`` | 19 | 4.6e-4 | 2.8e-7 | 4.0e-10 | 4.3e-13 |
| Monte Carlo, same seed, ``\sigma`` | 19 | 4.9e-4 | 3.4e-5 | 1.1e-5 | 4.0e-6 |
| Monte Carlo, new numbers, ``\sigma`` | 19 | 3.0e-2 | 2.2e-2 | 2.3e-2 | 2.5e-3 |

The same-seed coefficients follow the closed form down to the Monte Carlo noise floor, about ``10^{-5}``, then decay
slowly: the plateau rule of the fit stops there.
