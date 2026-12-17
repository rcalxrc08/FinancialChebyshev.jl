# The method types: ChebyshevProxyMethod (the settings and the inner pricer, before the fit) and FittedChebyshevProxy
# (one interpolant per maturity, what pricer accepts), and the validations, each a named @non_differentiable function.

"Name of the log-moneyness `log(K / F)` in the box of a [`ChebyshevProxyMethod`](@ref), `F` the forward."
const LOGMONEYNESS = :logmoneyness

"""
    ChebyshevProxyMethod(inner, box; tol = nothing, mindegree = 8, maxdegree = 32, plateau = 4, vega_threshold = nothing, nvalidation = 4)

A Chebyshev proxy of the pricing method `inner` (a `MonteCarloConfiguration`, a FinancialFFT or VibratoMonteCarlo
method, ...) over `box`, a `NamedTuple` of `(lower, upper)` bounds: one entry per model parameter that the proxy may
vary and one for the log-moneyness `log(K / F)`, `F` the forward, named `logmoneyness`. For instance
`(σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))`. [`fit`](@ref) turns it into a [`FittedChebyshevProxy`](@ref), the
method that `pricer` accepts.

# Keywords
- `tol`: the price tolerance of the trailing Chebyshev coefficients. `nothing` (the default): the standard error of
  the inner Monte Carlo price at the center of the box (the median over the log-moneyness nodes), or
  `sqrt(eps) * S0` for a method without randomness.
- `mindegree`, `maxdegree`: the first and the largest degree, an integer for every dimension or a tuple with one per
  dimension (the parameters in the order of `params`, then the log-moneyness).
- `plateau`: the degree of a dimension stops doubling when its trailing coefficients fall below `tol`, or when a
  doubling reduces them by less than this factor (a plateau, the noise floor of a Monte Carlo pricer), or at
  `maxdegree`.
- `vega_threshold`: the Black-Scholes vega above which the fit reports the implied volatility error; `nothing` means
  `S0 / 100` (1 bp of volatility is then at least `1e-4 S0 / 100` in price).
- `nvalidation`: the number of random parameter points (fixed seed) where the fit compares the proxy with `inner`
  between the log-moneyness nodes, one `inner` call each.
"""
struct ChebyshevProxyMethod{M <: AbstractMethod, B <: NamedTuple, R, D1, D2, P <: Real, V} <: AbstractMethod
    inner::M
    box::B
    tol::R
    mindegree::D1
    maxdegree::D2
    plateau::P
    vega_threshold::V
    nvalidation::Int
    function ChebyshevProxyMethod(inner::M, box::B; tol::R = nothing, mindegree::D1 = 8, maxdegree::D2 = 32, plateau::P = 4, vega_threshold::V = nothing, nvalidation::Integer = 4) where {M <: AbstractMethod, B <: NamedTuple, R <: Union{Nothing, Real}, D1 <: Union{Integer, Tuple{Vararg{Integer}}}, D2 <: Union{Integer, Tuple{Vararg{Integer}}}, P <: Real, V <: Union{Nothing, Real}}
        check_method_settings(box, tol, mindegree, maxdegree, plateau, nvalidation)
        return new{M, B, R, D1, D2, P, V}(inner, box, tol, mindegree, maxdegree, plateau, vega_threshold, Int(nvalidation))
    end
end

function check_method_settings(box::NamedTuple, tol, mindegree, maxdegree, plateau, nvalidation)
    haskey(box, LOGMONEYNESS) || throw(ArgumentError("the box needs the bounds of the log-moneyness log(K / F): add `$LOGMONEYNESS = (lower, upper)`"))
    for (name, bounds) in pairs(box)
        (bounds isa Tuple{Real, Real} && isfinite(bounds[1]) && isfinite(bounds[2]) && bounds[1] < bounds[2]) || throw(ArgumentError("the bounds of $name must be a tuple (lower, upper) of finite numbers with lower < upper, not $bounds"))
    end
    isnothing(tol) || tol > 0 || throw(DomainError(tol, "tol must be positive"))
    all(>(0), mindegree) || throw(DomainError(mindegree, "the degrees must be positive"))
    all(>(0), maxdegree) || throw(DomainError(maxdegree, "the degrees must be positive"))
    plateau > 1 || throw(DomainError(plateau, "plateau is a reduction factor per doubling: it must be larger than 1"))
    nvalidation >= 0 || throw(DomainError(nvalidation, "nvalidation must be non negative"))
    return nothing
end

# One maturity: the interpolants of the calls and of the puts over (params..., log-moneyness), fitted on the same
# smile calls (a put from the call by parity would carry the Monte Carlo error of the forward, which the inner pricer's
# puts do not), and what pricing needs next to them.
struct ChebyshevSlice{Tm, Tp, P <: ChebPoly, A <: Tuple}
    T::Tm                 # maturity
    call::P               # FastChebInterp interpolant of the call price, the log-moneyness last
    put::P                # same for the put
    dcall::A              # coefficients of the derivative of `call` along each parameter dimension (unit coordinates)
    dput::A               # same for `put`
    forward::Tp           # S0 exp(∫(r - d))
end

"""
    FittedChebyshevProxy

The pricing method returned by [`fit`](@ref): one Chebyshev interpolant per maturity over the fitted model parameters
and the log-moneyness. `pricer(model, underlying, zero_rate, proxy, payoff)` accepts an `EuropeanOption`, an
`EuropeanOptionSmile` (calls and puts) and, through FinancialMonteCarlo, an `EuropeanOptionSurface` of the fitted
maturities. The model must be of the fitted type with the parameters that were not fitted unchanged, and the underlying
and the zero rate those of the fit. `proxy.report` holds one `NamedTuple` per maturity: degrees, why each dimension
stopped, trailing coefficients, inner calls and the errors measured on the validation points.
"""
struct FittedChebyshevProxy{Params, Idx, M <: BaseProcess, U <: AbstractUnderlying, Z <: AbstractZeroRateCurve, S <: ChebyshevSlice, R} <: AbstractMethod
    model::M
    und::U
    zero_rate::Z
    slices::Vector{S}
    report::Vector{R}
    function FittedChebyshevProxy{Params, Idx}(model::M, und::U, zero_rate::Z, slices::Vector{S}, report::Vector{R}) where {Params, Idx, M, U, Z, S, R}
        return new{Params, Idx, M, U, Z, S, R}(model, und, zero_rate, slices, report)
    end
end

# The names of the fitted parameters, and their positions in FinancialMonteCarlo.get_parameters(model): both in the type,
# so that reading them from a model is inferred
fitted_parameters(::FittedChebyshevProxy{Params}) where {Params} = Params
fitted_indices(::FittedChebyshevProxy{Params, Idx}) where {Params, Idx} = Idx

# The positions of `params` in get_parameters(model), from FinancialMonteCarlo's parameter_names (every parameter of the
# model is a scalar, see check_fit_parameters)
parameter_indices(model::BaseProcess, params::Tuple) = map(p -> findfirst(==(p), FinancialMonteCarlo.parameter_names(typeof(model))), params)
maturities(proxy::FittedChebyshevProxy) = [slice.T for slice in proxy.slices]

# The proxy is evaluated on the CPU, on one thread.
FinancialMonteCarlo.execution_mode(::Union{ChebyshevProxyMethod, FittedChebyshevProxy}) = SerialMode()

function Base.show(io::IO, proxy::FittedChebyshevProxy)
    print(io, "FittedChebyshevProxy of ", nameof(typeof(proxy.model)), " over ", fitted_parameters(proxy), " and the log-moneyness, maturities ", maturities(proxy))
end

## Validations (not differentiated, #43 of FinancialCalibrator: named functions, no closures)

# A Monte Carlo inner method must use the same random numbers at every node (FinancialCalibrator.jl#71 report, §3).
check_inner(::AbstractMethod) = nothing
function check_inner(inner::MonteCarloConfiguration)
    inner.reseed && return nothing
    throw(ArgumentError("the inner MonteCarloConfiguration has reseed = false: every node would see new random numbers, so the price would be white noise along the parameters, the Chebyshev coefficients would not decay and the proxy would be worse than a single Monte Carlo price. Build it with reseed = true (the default)"))
end
check_inner(inner::ChebyshevProxyMethod) = throw(ArgumentError("the inner method of a ChebyshevProxyMethod cannot be another proxy"))

function check_fit_parameters(method::ChebyshevProxyMethod, model::BaseProcess, params::Tuple)
    isempty(params) && throw(ArgumentError("params must name at least one model parameter"))
    allunique(params) || throw(ArgumentError("params has repeated names: $params"))
    names = FinancialMonteCarlo.parameter_names(typeof(model))
    FinancialMonteCarlo.parameter_count(typeof(model)) == length(names) || throw(ArgumentError("$(nameof(typeof(model))) has parameters that are not scalars: not supported yet as a model of the proxy"))
    for p in params
        p === LOGMONEYNESS && throw(ArgumentError("$LOGMONEYNESS is not a model parameter: it is always a dimension of the proxy"))
        p in names || throw(ArgumentError("$(nameof(typeof(model))) has no parameter $p; its parameters are $names"))
        haskey(method.box, p) || throw(ArgumentError("the box has no bounds for $p"))
    end
    return nothing
end

function check_maturities(Ts::AbstractVector)
    isempty(Ts) && throw(ArgumentError("T must hold at least one maturity"))
    allunique(Ts) || throw(ArgumentError("repeated maturities in T: $Ts"))
    all(>(0), Ts) || throw(DomainError(Ts, "maturities must be positive"))
    return nothing
end

# The model, underlying and zero rate given to pricer must be those of the fit, except the fitted parameters.
function check_pricing_inputs(proxy::FittedChebyshevProxy, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve)
    Base.typename(typeof(model)) === Base.typename(typeof(proxy.model)) || throw(ArgumentError("the proxy was fitted on a $(nameof(typeof(proxy.model))), not on a $(nameof(typeof(model)))"))
    names = FinancialMonteCarlo.parameter_names(typeof(model))
    given = FinancialMonteCarlo.get_parameters(model)
    fitted = FinancialMonteCarlo.get_parameters(proxy.model)
    for i in eachindex(given, fitted)
        i in fitted_indices(proxy) && continue
        given[i] == fitted[i] || throw(ArgumentError("the parameter $(names[i]) is not a dimension of the proxy: it must stay at its fitted value $(fitted[i]), not $(given[i])"))
    end
    (und.S0 == proxy.und.S0 && dividend(und) == dividend(proxy.und)) || throw(ArgumentError("the underlying must be the one of the fit, $(proxy.und)"))
    zero_rate.r == proxy.zero_rate.r || throw(ArgumentError("the zero rate must be the one of the fit, $(proxy.zero_rate)"))
    return nothing
end

function slice_index(proxy::FittedChebyshevProxy, T::Number)
    i = findfirst(slice -> slice.T == T, proxy.slices)
    isnothing(i) && throw(ArgumentError("the proxy has no interpolant at maturity $T: it was fitted at $(maturities(proxy))"))
    return i
end

# The box check of FinancialCalibrator.jl#71 §6: FastChebInterp throws ArgumentError outside its domain, the design
# asks for a DomainError, raised here before any evaluation. The log-moneyness comes in unit coordinates, xk ∈ [-1, 1].
function check_box(proxy::FittedChebyshevProxy, slice::ChebyshevSlice, θ::Tuple, xk)
    lb, ub = slice.call.lb, slice.call.ub
    params = fitted_parameters(proxy)
    for i in eachindex(θ)
        lb[i] <= θ[i] <= ub[i] || throw(DomainError(θ[i], "the parameter $(params[i]) is outside the box [$(lb[i]), $(ub[i])] of the proxy"))
    end
    for x in xk
        -1 <= x <= 1 || throw(DomainError(from_unit(x, lb[end], ub[end]), "the log-moneyness log(K / F) is outside the box [$(lb[end]), $(ub[end])] of the proxy (forward $(slice.forward))"))
    end
    return nothing
end

function check_lengths(a::AbstractVector, b::AbstractVector)
    length(a) == length(b) || throw(DimensionMismatch("lengths $(length(a)) and $(length(b)) differ"))
    return nothing
end

ChainRulesCore.@non_differentiable check_method_settings(::Any, ::Any, ::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_inner(::Any)
ChainRulesCore.@non_differentiable check_fit_parameters(::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_maturities(::Any)
ChainRulesCore.@non_differentiable check_pricing_inputs(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable slice_index(::Any, ::Any)
ChainRulesCore.@non_differentiable check_box(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_lengths(::Any, ::Any)
ChainRulesCore.@non_differentiable parameter_indices(::Any, ::Any)
