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
fit
FittedChebyshevProxy
```

## Pricing

A [`FittedChebyshevProxy`](@ref) is a pricing method of FinancialMonteCarlo's interface:
`pricer(model, underlying, zero_rate, proxy, payoff)` with an `EuropeanOption`, an `EuropeanOptionSmile` or an
`EuropeanOptionSurface` of the fitted maturities.
