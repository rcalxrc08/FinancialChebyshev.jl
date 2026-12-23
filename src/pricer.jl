# Pricing on the plan: the call or the put interpolant of the maturity. A single option goes through FastChebInterp, a smile through the kernel of clenshaw.jl; a surface is a loop over its smiles (FinancialMonteCarlo).

# The parameters of the model that are dimensions of the proxy, a tuple in the order of the fit, read by name (no allocation)
function proxy_parameters(method::ChebyshevProxyMethod, model::BaseProcess)
    p = FinancialMonteCarlo.get_parameters(model)
    return map(key -> parameter_value(p, key), proxy_dimensions(method))
end

unit_parameters(slice::ChebyshevSlice, θ::Tuple) = ntuple(i -> to_unit(θ[i], slice.call.lb[i], slice.call.ub[i]), Val(length(θ)))

# The market of a slice: the spot, ∫r and ∫d to its maturity
market_at(slice::ChebyshevSlice, und, zero_rate) = (und.S0, integral(zero_rate.r, slice.T), integral(dividend(und), slice.T))
# Its forward, and the factor from the prices of the market of the fit to those of this one at the same K / F, the ratio of
# their S0 exp(-∫d) (scales_with_forward): 1 on the market of the fit.
market_scale(slice::ChebyshevSlice, (S0, rT, dT)::Tuple) = (S0 * exp(rT - dT), S0 * exp(-dT) / slice.carried_spot)

# The price of an option, and those of a smile, at the parameters θ (`names`: their dimensions, for the message of
# check_box) on a market (market_at). One reverse rule for each, in closed form: tracing the change of coordinates and the
# scaling cost Zygote as much as the interpolation.
function proxy_price(slice::ChebyshevSlice, names::Tuple, θ::Tuple, K, isCall::Bool, market::Tuple)
    forward, scale = market_scale(slice, market)
    check_box(names, slice, θ, K, forward)
    poly = isCall ? slice.call : slice.put
    return scale * poly(SVector(θ..., log(K / forward)))
end
function proxy_prices(slice::ChebyshevSlice, names::Tuple, θ::Tuple, K::AbstractVector, isCall::AbstractVector{Bool}, market::Tuple)
    forward, scale = market_scale(slice, market)
    check_box(names, slice, θ, K, forward)
    return scale .* smile_values(slice, unit_parameters(slice, θ), unit_logmoneyness.(K, forward, slice.call.lb[end], slice.call.ub[end]), isCall)
end

# The derivatives in (S0, ∫r, ∫d) from those in log F and in the logarithm of the scale: log F = log S0 + ∫r - ∫d, and
# the scale is S0 exp(-∫d) but for a constant.
market_tangent(market::Tuple, dlogF, dlogscale) = Tangent{typeof(market)}((dlogF + dlogscale) / market[1], dlogF, -(dlogF + dlogscale))

function ChainRulesCore.rrule(::typeof(proxy_price), slice::ChebyshevSlice, names::Tuple, θ::Tuple, K, isCall::Bool, market::Tuple)
    forward, scale = market_scale(slice, market)
    check_box(names, slice, θ, K, forward)
    value, slope = chebgradient(isCall ? slice.call : slice.put, SVector(θ..., log(K / forward)))
    price = scale * value
    project_K = ProjectTo(K)
    function proxy_price_pullback(Δ)
        Δp = unthunk(Δ)
        Δv = Δp * scale
        dk = Δv * slope[end]
        dθ = ntuple(i -> Δv * slope[i], Val(length(θ)))
        return NoTangent(), NoTangent(), NoTangent(), Tangent{typeof(θ)}(dθ...), project_K(dk / K), NoTangent(), market_tangent(market, -dk, Δp * price)
    end
    return price, proxy_price_pullback
end

function ChainRulesCore.rrule(::typeof(proxy_prices), slice::ChebyshevSlice, names::Tuple, θ::Tuple, K::AbstractVector, isCall::AbstractVector{Bool}, market::Tuple)
    forward, scale = market_scale(slice, market)
    check_box(names, slice, θ, K, forward)
    lb, ub = slice.call.lb, slice.call.ub
    values, values_pullback = ChainRulesCore.rrule(smile_values, slice, unit_parameters(slice, θ), unit_logmoneyness.(K, forward, lb[end], ub[end]), isCall)
    prices = scale .* values
    project_K = ProjectTo(K)
    function proxy_prices_pullback(Δ)
        Δp = unthunk(Δ)
        _, _, dxθ, dxk, _ = values_pullback(scale .* Δp)
        # the slopes of to_unit
        dθ = ntuple(i -> dxθ[i] * 2 / (ub[i] - lb[i]), Val(length(θ)))
        dk = dxk .* (2 / (ub[end] - lb[end]))
        return NoTangent(), NoTangent(), NoTangent(), Tangent{typeof(θ)}(dθ...), project_K(dk ./ K), NoTangent(), market_tangent(market, -sum(dk), sum(prices .* Δp))
    end
    return prices, proxy_prices_pullback
end

function FinancialMonteCarlo.plan_price(model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, method::ChebyshevProxyMethod, structure::ChebyshevFits, values, option::EuropeanOption)
    check_pricing_inputs(method, structure.inner, model, und, zero_rate)
    slice = fitted_slice(structure, method, maturity(option))
    return proxy_price(slice, proxy_dimensions(method), proxy_parameters(method, model), option.K, option.isCall, market_at(slice, und, zero_rate))
end

function FinancialMonteCarlo.plan_price(model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, method::ChebyshevProxyMethod, structure::ChebyshevFits, values, smile::EuropeanOptionSmile)
    check_pricing_inputs(method, structure.inner, model, und, zero_rate)
    slice = fitted_slice(structure, method, maturity(smile))
    return proxy_prices(slice, proxy_dimensions(method), proxy_parameters(method, model), smile.K, smile.isCall, market_at(slice, und, zero_rate))
end

# Reached by pricer with a ChebyshevProxyMethod, and by solve for the payoffs that a proxy does not price
function FinancialMonteCarlo.pricer(::BaseProcess, ::AbstractUnderlying, ::AbstractZeroRateCurve, ::ChebyshevProxyMethod, ::Union{AbstractPayoff, AbstractSmile})
    throw(ArgumentError("a ChebyshevProxyMethod prices EuropeanOption, EuropeanOptionSmile and EuropeanOptionSurface through a plan: plan = init(method, model, underlying, zero_rate; T), then solve(with_model(plan, model), payoff)"))
end
