# The fit, offline: per maturity, a tensor Chebyshev grid over (params..., log-moneyness) whose degrees double per
# dimension until the trailing coefficients fall below tol, plateau (a Chebfun-style chop: the noise floor of a seeded
# Monte Carlo pricer) or reach maxdegree. All the log-moneyness nodes of one parameter node are priced by one smile call.
# It runs in init, for the maturities given there, or at the first payoff of a maturity.

function FinancialMonteCarlo.plan_structure(method::ChebyshevProxyMethod, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve)
    check_model_parameters(method, model)
    params = proxy_dimensions(method)
    lb, ub = box_bounds(method.box, params)
    FT = float(price_type(model, und, zero_rate, lb, ub))
    check_float_type(FT)
    inner = init(method.inner, model, und, zero_rate)
    sliceType = ChebyshevSlice{FT, length(params) + 1, length(params)}
    reportType = fit_report_type(FT, params, Val(length(params) + 1))
    return ChebyshevFits{FT, sliceType, typeof(inner), reportType}(inner, FittedSlices(sliceType[]), reportType[], ReentrantLock())
end

"""
    init(method::ChebyshevProxyMethod, model, underlying, zero_rate; T = ())

Set up the Chebyshev proxy of `method.inner` for `model`: a FinancialMonteCarlo plan, priced with
`solve(with_model(plan, model), payoff)`. One interpolant per maturity over the dimensions of `method` and the
log-moneyness. The maturities in `T` (one or several) are fitted here, any other one at its first payoff: a fit costs one
`inner` smile per parameter node, so give the maturities in `T` when the pricing must be fast from the first call.

The parameters of the model that are not dimensions of the proxy are fixed at the values of `model`. The fit serves any
underlying and zero rate (`with_market(plan, underlying, zero_rate)`), with their derivatives, where the prices scale with the forward:
every model of FinancialMonteCarlo with a characteristic exponent, the lognormal mixtures and their shifted versions; for the
others (Bachelier) the market must be the one given here.

`plan.structure.reports` holds one `NamedTuple` per fitted maturity, in the order of the fits: the degrees, why each dimension
stopped, the trailing coefficients, the inner calls and the errors measured on the validation points.

# Arguments
- `method`: a [`ChebyshevProxyMethod`](@ref).
- `model`: the model, with plain numbers: differentiated parameters go to `with_model`.
- `underlying`, `zero_rate`: the market of the fit.
- `T`: the maturity or the maturities to fit now.

# Examples
```julia
method = ChebyshevProxyMethod(MonteCarloConfiguration(100_000, 1), (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
plan = init(method, BlackScholesProcess(0.2), Underlying(100.0, 0.01), ZeroRate(0.02); T = 1.0)
solve(with_model(plan, BlackScholesProcess(0.25)), EuropeanOption(1.0, 105.0))

# the second volatility of a mixture and the shift of a shifted model
# (AnalyticMethod from FinancialClosedForms)
mixture = ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), logmoneyness = (-0.5, 0.3)))
init(mixture, ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1), Underlying(100.0, 0.01), ZeroRate(0.02); T = [0.5, 1.0])
```
"""
@inline function FinancialMonteCarlo.init(method::ChebyshevProxyMethod, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve; T = ())
    check_maturities(T)
    structure = plan_structure(method, model, und, zero_rate)
    foreach(t -> fitted_slice(structure, method, t), T)
    return PricingPlan(method, model, und, zero_rate, structure, plan_values(method, structure, model))
end

# The interpolants of a maturity, fitted at the first call and then kept.
function fitted_slice(structure::ChebyshevFits{FT}, method::ChebyshevProxyMethod, T) where {FT}
    maturity = convert(FT, T)
    slices = @atomic structure.fitted.slices
    i = slice_index(slices, maturity)
    return i == 0 ? fit_slice!(structure, method, maturity) : @inbounds slices[i]
end
@noinline function fit_slice!(structure::ChebyshevFits, method::ChebyshevProxyMethod, maturity)
    return @lock structure.lock begin
        slices = @atomic structure.fitted.slices
        # fitted by another thread while this one waited for the lock?
        i = slice_index(slices, maturity)
        if i == 0
            slice, report = fit_maturity(method, structure.inner, maturity)
            push!(structure.reports, convert(eltype(structure.reports), report))
            @atomic structure.fitted.slices = push!(copy(slices), slice)
            slice
        else
            slices[i]
        end
    end
end
# The position of the maturity, 0 where it is not fitted
function slice_index(slices::Vector{<:ChebyshevSlice}, maturity)
    for i in eachindex(slices)
        @inbounds slices[i].T == maturity && return i
    end
    return 0
end
ChainRulesCore.@non_differentiable fitted_slice(::Any, ::Any, ::Any)

# A size chosen from a tolerance may grow (FinancialMonteCarlo.widen!); the box of a proxy does not. The call fits the
# maturity of the payoffs if it was not yet, and throws where the box does not hold them (DomainError):
# FinancialCalibrator makes it for every smile before it starts, so a box that misses a strike is an error there.
function FinancialMonteCarlo.widen!(model, und, zero_rate, method::ChebyshevProxyMethod, structure::ChebyshevFits, payoff::Union{EuropeanOption, EuropeanOptionSmile})
    check_pricing_inputs(method, structure.inner, model, und, zero_rate)
    slice = fitted_slice(structure, method, maturity(payoff))
    forward, _ = market_scale(slice, market_at(slice, und, zero_rate))
    check_box(proxy_dimensions(method), slice, proxy_parameters(method, model), unit_logmoneyness.(payoff.K, forward, slice.call.lb[end], slice.call.ub[end]))
    return false
end

# Degrees as one tuple of length N (the parameters, then the log-moneyness)
degree_tuple(n::Integer, ::Val{N}) where {N} = ntuple(_ -> Int(n), Val(N))
function degree_tuple(n::Tuple, ::Val{N}) where {N}
    length(n) == N || throw(ArgumentError("one degree per dimension: $N (the parameters, then the log-moneyness), not $n"))
    return Int.(n)
end

# The box as two SVectors, in the order of params then the log-moneyness, in one floating point type
function box_bounds(box::NamedTuple, params::Tuple)
    names = (params..., LOGMONEYNESS)
    lo = map(key -> parameter_bounds(box, key)[1], names)
    hi = map(key -> parameter_bounds(box, key)[2], names)
    Td = float(promote_type(map(typeof, lo)..., map(typeof, hi)...))
    N = length(names)
    return SVector{N, Td}(lo), SVector{N, Td}(hi)
end

# The model at the parameter node θ: the parameters (or tuple elements) `keys` set to θ, the others kept (get_parameters,
# then with_parameters by name)
node_model(model::BaseProcess, keys::Tuple, θ::Tuple) = FinancialMonteCarlo.with_parameters(model, merge_parameters(FinancialMonteCarlo.get_parameters(model), keys, θ))

# The calls and the puts at every strike of `smile` (call_put_smile) at the parameter node θ, on the plan of the inner
# method: its grids and its FFTs serve every node. The sizes that it chose from a tolerance grow where the node needs
# more, so the nodes are priced on a common grid.
function price_node(::Type{FT}, inner::PricingPlan, params::Tuple, θ::Tuple, smile) where {FT}
    plan = with_model(inner, node_model(inner.model, params, θ))
    FinancialMonteCarlo.widen!(plan, smile) && (plan = with_model(plan, plan.model))
    prices = convert(Vector{FT}, solve(plan, smile))
    n = length(smile.K) ÷ 2
    check_lengths(prices, smile.K)
    return prices[1:n], prices[(n+1):(2*n)]
end

call_put_smile(T, strikes::AbstractVector) = EuropeanOptionSmile(T, vcat(strikes, strikes), vcat(fill(true, length(strikes)), fill(false, length(strikes))))

center(lb, ub) = (lb .+ ub) ./ 2

# The default tolerance: the standard error of the inner Monte Carlo price at the center of the box (the median over the
# log-moneyness nodes: the largest, that of the deep in-the-money calls, is mostly the noise of the forward, which the
# seeded nodes share): an interpolation error below the Monte Carlo error buys nothing (design choice 1).
function default_tol(method::MonteCarloConfiguration, inner::PricingPlan, params, T, strikes, θc)
    var = FinancialMonteCarlo.variance(node_model(inner.model, params, θc), inner.underlying, inner.zero_rate, method, call_put_smile(T, strikes))
    return sqrt(median(var) / method.Nsim), 1
end
# A method without randomness: a relative tolerance on the scale of the spot
default_tol(::AbstractMethod, inner::PricingPlan, params, T, strikes, θc) = sqrt(eps(float(typeof(inner.underlying.S0)))) * inner.underlying.S0, 0

# Largest |c| over the last two degrees of each dimension
function trailing(coefs::AbstractArray{<:Any, N}) where {N}
    return ntuple(Val(N)) do dim
        n = size(coefs, dim)
        tail = selectdim(coefs, dim, max(1, n-1):n)
        maximum(abs, tail)
    end
end

# The prices by parameter node, keyed by the exact position j / n of the node in each parameter dimension and the
# log-moneyness degree they were priced at: the Chebyshev points of degree 2n contain those of degree n, so a doubling
# reuses them. The log-moneyness nodes are free (one smile call prices them all): every node is priced at the largest
# log-moneyness degree, and a lower degree that divides it takes a subset of those nodes; otherwise (a maxdegree that the
# doublings do not reach) it is priced again at its own degree.
struct NodePrices{FT, d}
    prices::Dict{Tuple{NTuple{d, Rational{Int}}, Int}, Tuple{Vector{FT}, Vector{FT}}}
end
NodePrices{FT, d}() where {FT, d} = NodePrices{FT, d}(Dict{Tuple{NTuple{d, Rational{Int}}, Int}, Tuple{Vector{FT}, Vector{FT}}}())
priced_degree(nk::Int, nk_max::Int) = nk_max % nk == 0 ? nk_max : nk

# The calls and the puts on the tensor grid of the degrees `deg` (the parameters, then the log-moneyness)
function grid_prices!(nodes::NodePrices{FT, d}, inner::PricingPlan, params::NTuple{d, Any}, T, forward, lb::SVector{N, FT}, ub::SVector{N, FT}, deg::NTuple{N, Int}, nk_max::Int) where {FT, d, N}
    θ_nodes = ntuple(i -> chebpoints(deg[i], lb[i], ub[i]), Val(d))
    nk = priced_degree(deg[N], nk_max)
    step = nk ÷ deg[N]
    smile = call_put_smile(T, forward .* exp.(chebpoints(nk, lb[N], ub[N])))
    calls = Array{FT, N}(undef, map(n -> n + 1, deg))
    puts = similar(calls)
    for I in CartesianIndices(ntuple(i -> deg[i] + 1, Val(d)))
        key = (ntuple(i -> (I[i] - 1) // deg[i], Val(d)), nk)
        node_calls, node_puts = get!(() -> price_node(FT, inner, params, ntuple(i -> θ_nodes[i][I[i]], Val(d)), smile), nodes.prices, key)
        # nk + 1 = deg[N] * step + 1 prices each (price_node checks their number): every index below is in range
        @inbounds for j = 0:deg[N]
            calls[I, j+1] = node_calls[j*step+1]
            puts[I, j+1] = node_puts[j*step+1]
        end
    end
    return calls, puts
end

# Why the degree of a dimension stops, or :running, and the next one
function degree_status(status::Symbol, tr, previous_tr, doubled::Bool, tol, plateau, deg::Int, maxdeg::Int)
    status === :running || return status
    tr < tol && return :tol
    doubled && tr * plateau > previous_tr && return :plateau
    return deg >= maxdeg ? :maxdegree : :running
end

@muladd function fit_maturity(method::ChebyshevProxyMethod, inner::PricingPlan, T::FT) where {FT}
    params = proxy_dimensions(method)
    d = length(params)
    N = d + 1
    (; underlying, zero_rate) = inner
    lb, ub = map(FT, box_bounds(method.box, params)[1]), map(FT, box_bounds(method.box, params)[2])
    S0 = convert(FT, underlying.S0)
    rT = convert(FT, integral(zero_rate.r, T))
    dT = convert(FT, integral(dividend(underlying), T))
    forward = S0 * exp(rT - dT)
    nmin = degree_tuple(method.mindegree, Val(N))
    nmax = degree_tuple(method.maxdegree, Val(N))
    all(nmin .<= nmax) || throw(ArgumentError("mindegree $nmin must not exceed maxdegree $nmax"))

    θc = Tuple(center(lb, ub))[1:d]
    tol_, tol_calls = isnothing(method.tol) ? default_tol(method.inner, inner, params, T, forward .* exp.(chebpoints(nmin[N], lb[N], ub[N])), θc) : (method.tol, 0)
    tol = convert(FT, tol_)

    nodes = NodePrices{FT, d}()
    deg = nmin
    call, put, tr = fit_degrees!(nodes, inner, params, T, forward, lb, ub, deg, nmax)
    status = ntuple(i -> degree_status(:running, tr[i], tr[i], false, tol, method.plateau, deg[i], nmax[i]), Val(N))
    while any(==(:running), status)
        previous_deg, previous_tr, previous_status = deg, tr, status
        deg = ntuple(i -> previous_status[i] === :running ? min(2 * previous_deg[i], nmax[i]) : previous_deg[i], Val(N))
        call, put, tr = fit_degrees!(nodes, inner, params, T, forward, lb, ub, deg, nmax)
        status = ntuple(i -> degree_status(previous_status[i], tr[i], previous_tr[i], previous_deg[i] < deg[i], tol, method.plateau, deg[i], nmax[i]), Val(N))
    end
    any(==(:maxdegree), status) && @warn "Chebyshev proxy at T = $T: dimensions $([name for (name, s) in zip((params..., LOGMONEYNESS), status) if s === :maxdegree]) reached maxdegree $nmax with trailing coefficients $tr above tol = $tol"

    dcall = ntuple(i -> chebder_dim(call.coefs, i), Val(d))
    dput = ntuple(i -> chebder_dim(put.coefs, i), Val(d))
    slice = ChebyshevSlice{FT, N, d}(T, call, put, dcall, dput, S0 * exp(-dT))
    validation = validate(method, slice, inner, T, S0, forward, deg[N], rT / T, dT / T)
    report = (T = T, params = params, degrees = deg, status = status, trailing = tr, floor = maximum(tr), tol = tol, calls = tol_calls + length(nodes.prices) + method.nvalidation, nodes = prod(ntuple(i -> deg[i] + 1, Val(d))) * (priced_degree(deg[N], nmax[N]) + 1), validation...)
    return slice, report
end

# The interpolants of the degrees `deg` and their trailing coefficients
function fit_degrees!(nodes, inner, params, T, forward, lb, ub, deg, nmax)
    calls, puts = grid_prices!(nodes, inner, params, T, forward, lb, ub, deg, last(nmax))
    call, put = chebinterp(calls, lb, ub; tol = 0), chebinterp(puts, lb, ub; tol = 0)
    return call, put, max.(trailing(call.coefs), trailing(put.coefs))
end

safe_impv(S0, K, r, T, price, d) =
    try
        v = blsimpv(S0, K, r, T, price, d, true)
        isfinite(v) && v > 0 ? v : oftype(v, NaN)
    catch
        oftype(float(price), NaN)
    end

# Out-of-sample errors: nvalidation random parameter points (fixed seed), at the log-moneyness halfway (in angle)
# between the Chebyshev nodes, against the inner pricer. The implied volatility error is reported on the points whose
# Black-Scholes vega is at least the threshold: the large volatility errors sit in the deep in-the-money, low volatility
# corner, where the price carries almost no volatility (design choice 3).
@muladd function validate(method::ChebyshevProxyMethod, slice::ChebyshevSlice{FT, N, d}, inner::PricingPlan, T::FT, S0::FT, forward::FT, nk::Int, r::FT, dv::FT) where {FT, N, d}
    params = proxy_dimensions(method)
    (; lb, ub) = slice.call
    vega_threshold = convert(FT, something(method.vega_threshold, S0 / 100))
    ks = [lb[N] + (1 + cospi(FT(2 * j + 1) / (2 * nk))) * (ub[N] - lb[N]) / 2 for j = 0:(nk-1)]
    strikes = forward .* exp.(ks)
    smile = call_put_smile(T, strikes)
    xk = to_unit.(ks, lb[N], ub[N])
    rng = MersenneTwister(0)
    price_error, vol_error = zero(FT), zero(FT)
    vega_points, failures = 0, 0
    for _ = 1:method.nvalidation
        θ = ntuple(i -> lb[i] + rand(rng, FT) * (ub[i] - lb[i]), Val(d))
        ref, refput = price_node(FT, inner, params, θ, smile)
        xθ = ntuple(i -> to_unit(θ[i], lb[i], ub[i]), Val(d))
        prx = smile_values(slice, xθ, xk, fill(true, nk))
        prxput = smile_values(slice, xθ, xk, fill(false, nk))
        price_error = max(price_error, maximum(abs, prx .- ref), maximum(abs, prxput .- refput))
        for j in eachindex(strikes)
            σref = safe_impv(S0, strikes[j], r, T, ref[j], dv)
            isnan(σref) && continue
            blsvega(S0, strikes[j], r, T, σref, dv) >= vega_threshold || continue
            vega_points += 1
            σprx = safe_impv(S0, strikes[j], r, T, prx[j], dv)
            if isnan(σprx)
                failures += 1
            else
                vol_error = max(vol_error, abs(σprx - σref))
            end
        end
    end
    return (price_error = price_error, vol_error = vol_error, vega_threshold = vega_threshold, vega_points = vega_points, vol_failures = failures)
end
