# pricer with a fitted proxy: the call or the put interpolant of the maturity. A single option goes through
# FastChebInterp (its own rrule), a smile through the kernel of clenshaw.jl.

# The fitted parameters of the model, a tuple in the order of the fit
proxy_parameters(proxy::FittedChebyshevProxy, model::BaseProcess) = map(name -> getproperty(model, name), fitted_parameters(proxy))

unit_parameters(slice::ChebyshevSlice, θ::Tuple) = ntuple(i -> to_unit(θ[i], slice.call.lb[i], slice.call.ub[i]), Val(length(θ)))

"""
    pricer(model, underlying, zero_rate, proxy::FittedChebyshevProxy, option::EuropeanOption)
    pricer(model, underlying, zero_rate, proxy::FittedChebyshevProxy, smile::EuropeanOptionSmile)

Price from the Chebyshev proxy (see [`fit`](@ref)). A parameter or a log-moneyness outside the box of the proxy throws
a `DomainError`; a maturity that was not fitted, a model of another type, a change of a parameter that is not a
dimension of the proxy, or another underlying or zero rate throw an `ArgumentError`.
"""
function FinancialMonteCarlo.pricer(model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, proxy::FittedChebyshevProxy, option::EuropeanOption)
    check_pricing_inputs(proxy, model, und, zero_rate)
    slice = proxy.slices[slice_index(proxy, maturity(option))]
    θ = proxy_parameters(proxy, model)
    k = log(option.K / slice.forward)
    check_box(proxy, slice, θ, (k,))
    poly = option.isCall ? slice.call : slice.put
    return poly(SVector(θ..., k))
end

function FinancialMonteCarlo.pricer(model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, proxy::FittedChebyshevProxy, smile::EuropeanOptionSmile)
    check_pricing_inputs(proxy, model, und, zero_rate)
    slice = proxy.slices[slice_index(proxy, maturity(smile))]
    θ = proxy_parameters(proxy, model)
    ks = log.(smile.K ./ slice.forward)
    check_box(proxy, slice, θ, ks)
    lbk, ubk = slice.call.lb[end], slice.call.ub[end]
    return smile_values(slice, unit_parameters(slice, θ), to_unit.(ks, lbk, ubk), smile.isCall)
end

function FinancialMonteCarlo.pricer(::BaseProcess, ::AbstractUnderlying, ::AbstractZeroRateCurve, ::ChebyshevProxyMethod, ::Union{AbstractPayoff, AbstractSmile})
    throw(ArgumentError("a ChebyshevProxyMethod prices only once fitted: proxy = fit(method, model, underlying, zero_rate; params, T), then pricer(model, underlying, zero_rate, proxy, payoff)"))
end
