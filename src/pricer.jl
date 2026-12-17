# pricer with a fitted proxy: the call or the put interpolant of the maturity. A single option goes through
# FastChebInterp (its own rrule), a smile through the kernel of clenshaw.jl.

# The fitted parameters of the model, a tuple in the order of the fit, read by name (no allocation)
function proxy_parameters(proxy::FittedChebyshevProxy, model::BaseProcess)
    p = FinancialMonteCarlo.get_parameters(model)
    return map(key -> parameter_value(p, key), fitted_parameters(proxy))
end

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
    lbk, ubk = slice.call.lb[end], slice.call.ub[end]
    check_box(proxy, slice, θ, (unit_logmoneyness(option.K, slice.forward, lbk, ubk),))
    poly = option.isCall ? slice.call : slice.put
    return poly(SVector(θ..., log(option.K / slice.forward)))
end

function FinancialMonteCarlo.pricer(model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, proxy::FittedChebyshevProxy, smile::EuropeanOptionSmile)
    check_pricing_inputs(proxy, model, und, zero_rate)
    slice = proxy.slices[slice_index(proxy, maturity(smile))]
    θ = proxy_parameters(proxy, model)
    lbk, ubk = slice.call.lb[end], slice.call.ub[end]
    xk = unit_logmoneyness.(smile.K, slice.forward, lbk, ubk)
    check_box(proxy, slice, θ, xk)
    return smile_values(slice, unit_parameters(slice, θ), xk, smile.isCall)
end

function FinancialMonteCarlo.pricer(::BaseProcess, ::AbstractUnderlying, ::AbstractZeroRateCurve, ::ChebyshevProxyMethod, ::Union{AbstractPayoff, AbstractSmile})
    throw(ArgumentError("a ChebyshevProxyMethod prices only once fitted: proxy = fit(method, model, underlying, zero_rate; params, T), then pricer(model, underlying, zero_rate, proxy, payoff)"))
end
