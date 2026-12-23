```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Reference</span> Every documented name</p>
```

# API reference

```@raw html
</div>
```

## Module

```@docs
FinancialChebyshev
```

## The method and the fit

```@docs
ChebyshevProxyMethod
FinancialMonteCarlo.init(::ChebyshevProxyMethod, ::FinancialMonteCarlo.BaseProcess, ::FinancialMonteCarlo.AbstractUnderlying, ::FinancialMonteCarlo.AbstractZeroRateCurve)
```

## Pricing

`init` returns a plan of [FinancialMonteCarlo](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/), whose verbs this
package exports again:

- `solve(plan, payoff)`: the price of an `EuropeanOption`, the prices of an `EuropeanOptionSmile` or of an
  `EuropeanOptionSurface`;
- `with_model(plan, model)`: the same fit for other parameters, numbers or AD numbers;
- `with_market(plan, underlying, zero_rate)`: the same fit in another market.

`pricer` with a `ChebyshevProxyMethod` throws: a proxy fitted for one price would cost more than the price.
