# FinancialChebyshev.jl

Chebyshev proxies of slow option pricers, for calibration. Work in progress: no release yet.

`ChebyshevProxyMethod` will wrap any pricing method of the FinancialMonteCarlo.jl ecosystem: Monte Carlo
(FinancialMonteCarlo.jl, VibratoMonteCarlo.jl), Fourier (FinancialFFT.jl) or closed form (FinancialClosedForms.jl).
Inside a box of model parameters and log-moneyness, the method replaces the inner pricer with a Chebyshev interpolant.
The interpolant is fitted once, offline, and evaluated with the Clenshaw recurrence, so a calibration loop no longer
calls the slow pricer. The interpolation error decays exponentially in the degree for prices analytic in the
parameters.

Reference: M. Gaß, K. Glau, M. Mahlstedt, M. Mair, *Chebyshev interpolation for parametric option pricing*,
Finance and Stochastics 22, 701–731 (2018).

## Planned design (rcalxrc08/FinancialCalibrator.jl#71)

- `proxy = fit(ChebyshevProxyMethod(inner, box; tol), model, und, zero_rate)` returns a fitted method that `pricer`
  accepts.
- One interpolant per maturity, over the chosen model parameters and the log-moneyness.
- The degree comes from a tolerance: it is doubled per dimension until the last coefficients fall below `tol`.
- A full tensor grid at first (FastChebInterp.jl, up to 3-4 dimensions); low-rank tensors later.
- A price outside the box throws a `DomainError`.
- Automatic differentiation through the proxy: ForwardDiff and Zygote first.
- Monte Carlo inner methods use the same random numbers at every node, so the price is smooth in the parameters.
