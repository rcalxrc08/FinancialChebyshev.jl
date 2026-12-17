# The offline fit: per maturity, a tensor Chebyshev grid over (params..., log-moneyness) whose degrees double per
# dimension until the trailing coefficients fall below tol, plateau (a Chebfun-style chop: the noise floor of a seeded
# Monte Carlo pricer) or reach maxdegree. All the log-moneyness nodes of one parameter node are priced by one smile call.

"""
    fit(method::ChebyshevProxyMethod, model, underlying, zero_rate; params = (:σ,), T)

Fit the Chebyshev proxy of `method.inner` for `model` over the parameters `params` and the log-moneyness, at the
maturity or the vector of maturities `T`. Each element of `params` is a name of a scalar parameter among the keys of
`FinancialMonteCarlo.get_parameters(model)` (for a `ShiftedProcess`, those of its inner model and the shift `α`), or
`(name, i)`, the element `i` of a tuple parameter (`(:η, 2)`, the second volatility of a `LogNormalMixture`); each
needs bounds in `method.box`. The other parameters of the model, the underlying and the zero rate are fixed at the
given values. Returns a [`FittedChebyshevProxy`](@ref), for `pricer`, whose `report` holds the diagnostics of each
maturity.

A `MonteCarloConfiguration` with `reseed = false` is refused (`ArgumentError`): the proxy needs the same random
numbers at every node.

# Examples
```julia
method = ChebyshevProxyMethod(MonteCarloConfiguration(100_000, 1), (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3)))
proxy = fit(method, BlackScholesProcess(0.2), Underlying(100.0, 0.01), ZeroRate(0.02); params = (:σ,), T = 1.0)
pricer(BlackScholesProcess(0.25), Underlying(100.0, 0.01), ZeroRate(0.02), proxy, EuropeanOption(1.0, 105.0))

# the second volatility of a mixture and the shift of a shifted model
# (AnalyticMethod from FinancialClosedForms)
mixture = ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), logmoneyness = (-0.5, 0.3)))
fit(mixture, ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1), Underlying(100.0, 0.01), ZeroRate(0.02); params = ((:η, 2), :α), T = 1.0)
```
"""
function fit(method::ChebyshevProxyMethod, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve; params = (:σ,), T)
    check_inner(method.inner)
    params_ = map(parameter_key, Tuple(params))
    check_fit_parameters(method, model, params_)
    Ts = T isa Number ? [T] : collect(T)
    check_maturities(Ts)
    fitted = [fit_maturity(method, model, und, zero_rate, params_, t) for t in Ts]
    return FittedChebyshevProxy{params_}(model, und, zero_rate, first.(fitted), last.(fitted))
end

# Degrees as one tuple of length N (the parameters, then the log-moneyness)
degree_tuple(n::Integer, N::Integer) = ntuple(_ -> Int(n), N)
function degree_tuple(n::Tuple, N::Integer)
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
# then set_parameters! by name)
node_model(model::BaseProcess, keys::Tuple, θ::Tuple) = FinancialMonteCarlo.set_parameters!(model, with_parameters(FinancialMonteCarlo.get_parameters(model), keys, θ))

function price_node(inner::AbstractMethod, model::BaseProcess, params::Tuple, θ::Tuple, und, zero_rate, T, strikes::AbstractVector)
    prices = collect(pricer(node_model(model, params, θ), und, zero_rate, inner, call_put_smile(T, strikes)))
    n = length(strikes)
    check_lengths(prices, 1:(2*n))
    return prices[1:n], prices[(n+1):(2*n)]
end

call_put_smile(T, strikes::AbstractVector) = EuropeanOptionSmile(T, vcat(strikes, strikes), vcat(fill(true, length(strikes)), fill(false, length(strikes))))

center(lb, ub) = (lb .+ ub) ./ 2

# The default tolerance: the standard error of the inner Monte Carlo price at the center of the box (the median over the
# log-moneyness nodes: the largest, that of the deep in-the-money calls, is mostly the noise of the forward, which the
# seeded nodes share): an interpolation error below the Monte Carlo error buys nothing (design choice 1).
function default_tol(inner::MonteCarloConfiguration, model, params, und, zero_rate, T, strikes, θc)
    var = FinancialMonteCarlo.variance(node_model(model, params, θc), und, zero_rate, inner, call_put_smile(T, strikes))
    return sqrt(median(var) / inner.Nsim), 1
end
# A method without randomness: a relative tolerance on the scale of the spot
default_tol(::AbstractMethod, model, params, und, zero_rate, T, strikes, θc) = sqrt(eps(float(typeof(und.S0)))) * und.S0, 0

# Largest |c| over the last two degrees of each dimension
function trailing(coefs::AbstractArray{<:Any, N}) where {N}
    return ntuple(Val(N)) do dim
        n = size(coefs, dim)
        tail = selectdim(coefs, dim, max(1, n - 1):n)
        maximum(abs, tail)
    end
end

@muladd function fit_maturity(method::ChebyshevProxyMethod, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve, params::Tuple, T::Number)
    d = length(params)
    N = d + 1
    lb, ub = box_bounds(method.box, params)
    rT = integral(zero_rate.r, T)
    dT = integral(dividend(und), T)
    forward = und.S0 * exp(rT - dT)
    nmin = degree_tuple(method.mindegree, N)
    nmax = degree_tuple(method.maxdegree, N)
    all(nmin .<= nmax) || throw(ArgumentError("mindegree $nmin must not exceed maxdegree $nmax"))

    knodes(nk) = chebpoints(nk, lb[N], ub[N])
    θc = Tuple(center(lb, ub))[1:d]
    tol_, extra_calls = isnothing(method.tol) ? default_tol(method.inner, model, params, und, zero_rate, T, forward .* exp.(knodes(nmin[N])), θc) : (method.tol, 0)
    tol = tol_

    # Prices by parameter node, keyed by the exact position j / n of the node in each parameter dimension: the Chebyshev
    # points of degree 2n contain those of degree n, so a doubling reuses them. The log-moneyness nodes are free (one
    # smile call prices them all): every node is priced at the largest log-moneyness degree, and a lower degree that
    # divides it takes a subset of those nodes; otherwise (a maxdegree that the doublings do not reach) it is priced
    # again at its own degree.
    cache = Dict{Any, Any}()
    calls = Ref(extra_calls)
    priced_degree(nk) = nmax[N] % nk == 0 ? nmax[N] : nk
    function grid(deg)
        nodes = ntuple(i -> chebpoints(deg[i], lb[i], ub[i]), Val(d))
        nkp = priced_degree(deg[N])
        step = nkp ÷ deg[N]
        strikes = forward .* exp.(knodes(nkp))
        smiles = map(CartesianIndices(map(n -> n + 1, deg[1:d]))) do I
            key = (ntuple(i -> (I[i] - 1) // deg[i], Val(d)), nkp)
            get!(cache, key) do
                calls[] += 1
                price_node(method.inner, model, params, ntuple(i -> nodes[i][I[i]], Val(d)), und, zero_rate, T, strikes)
            end
        end
        calls_ = Array{eltype(first(smiles)[1]), N}(undef, map(n -> n + 1, deg))
        puts_ = similar(calls_)
        # smiles has the size of the first d dimensions of calls_, and each of its smiles nkp + 1 = deg[N] * step + 1
        # prices (price_node checks their number): every index below is in range
        @inbounds for J in CartesianIndices(calls_)
            I = CartesianIndex(Tuple(J)[1:d])
            j = (J[N] - 1) * step + 1
            calls_[J] = smiles[I][1][j]
            puts_[J] = smiles[I][2][j]
        end
        return calls_, puts_
    end

    deg = nmin
    status = fill(:running, N)
    previous = nothing
    local call, put, tr
    while true
        vcall, vput = grid(deg)
        call = chebinterp(vcall, lb, ub; tol = 0)
        put = chebinterp(vput, lb, ub; tol = 0)
        tr = max.(trailing(call.coefs), trailing(put.coefs))
        next = collect(deg)
        for i = 1:N
            status[i] === :running || continue
            if tr[i] < tol
                status[i] = :tol
            elseif !isnothing(previous) && previous.deg[i] < deg[i] && tr[i] * method.plateau > previous.tr[i]
                status[i] = :plateau
            elseif deg[i] >= nmax[i]
                status[i] = :maxdegree
            else
                next[i] = min(2 * deg[i], nmax[i])
            end
        end
        all(!=(:running), status) && break
        previous = (deg = deg, tr = tr)
        deg = Tuple(next)
    end
    any(==(:maxdegree), status) && @warn "Chebyshev proxy at T = $T: dimensions $(collect((params..., LOGMONEYNESS))[status .== :maxdegree]) reached maxdegree $nmax with trailing coefficients $tr above tol = $tol"

    dcall = ntuple(i -> chebder_dim(call.coefs, i), Val(d))
    dput = ntuple(i -> chebder_dim(put.coefs, i), Val(d))
    slice = ChebyshevSlice(T, call, put, dcall, dput, forward)
    validation = validate(method, slice, model, params, und, zero_rate, T, lb, ub, deg[N], rT / T, dT / T, calls)
    report = (T = T, params = params, degrees = deg, status = Tuple(status), trailing = tr, floor = maximum(tr), tol = tol, calls = calls[], nodes = prod(map(n -> n + 1, deg[1:d])) * (priced_degree(deg[N]) + 1), validation...)
    return slice, report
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
@muladd function validate(method, slice, model, params, und, zero_rate, T, lb, ub, nk, r, dv, calls)
    d = length(params)
    N = d + 1
    Td = eltype(lb)
    vega_threshold = something(method.vega_threshold, und.S0 / 100)
    ks = [lb[N] + (1 + cospi(Td(2 * j + 1) / (2 * nk))) * (ub[N] - lb[N]) / 2 for j = 0:(nk-1)]
    strikes = slice.forward .* exp.(ks)
    xk = to_unit.(ks, lb[N], ub[N])
    rng = MersenneTwister(0)
    price_error = zero(Td)
    vol_error = zero(Td)
    nvega, failures = 0, 0
    for _ = 1:method.nvalidation
        θ = ntuple(i -> lb[i] + rand(rng, Td) * (ub[i] - lb[i]), Val(d))
        ref, refput = price_node(method.inner, model, params, θ, und, zero_rate, T, strikes)
        calls[] += 1
        xθ = ntuple(i -> to_unit(θ[i], lb[i], ub[i]), Val(d))
        prx = smile_values(slice, xθ, xk, fill(true, nk))
        prxput = smile_values(slice, xθ, xk, fill(false, nk))
        price_error = max(price_error, maximum(abs, prx .- ref), maximum(abs, prxput .- refput))
        for j in eachindex(strikes)
            σref = safe_impv(und.S0, strikes[j], r, T, ref[j], dv)
            isnan(σref) && continue
            blsvega(und.S0, strikes[j], r, T, σref, dv) >= vega_threshold || continue
            nvega += 1
            σprx = safe_impv(und.S0, strikes[j], r, T, prx[j], dv)
            if isnan(σprx)
                failures += 1
            else
                vol_error = max(vol_error, abs(σprx - σref))
            end
        end
    end
    return (price_error = price_error, vol_error = vol_error, vega_threshold = vega_threshold, vega_points = nvega, vol_failures = failures)
end
