# The method types: ChebyshevProxyMethod (the settings and the inner pricer, before the fit) and FittedChebyshevProxy
# (one interpolant per maturity, what pricer accepts), and the validations, each a named @non_differentiable function.

"Name of the log-moneyness `log(K / F)` in the box of a [`ChebyshevProxyMethod`](@ref), `F` the forward."
const LOGMONEYNESS = :logmoneyness

"""
    ChebyshevProxyMethod(inner, box; tol = nothing, mindegree = 8, maxdegree = 32, plateau = 4, vega_threshold = nothing, nvalidation = 4)

A Chebyshev proxy of the pricing method `inner` (a `MonteCarloConfiguration`, a FinancialFFT or VibratoMonteCarlo
method, ...) over `box`, a `NamedTuple` of `(lower, upper)` bounds: one entry per model parameter that the proxy may
vary and one for the log-moneyness `log(K / F)`, `F` the forward, named `logmoneyness`. For instance
`(σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))`. The names are those of `FinancialMonteCarlo.get_parameters` of the
model (a `ShiftedProcess` adds its shift `α` to those of its inner model). A tuple parameter (the volatilities `η` or the
weights `λ` of a `LogNormalMixture`) takes a tuple of bounds with one entry per element, `nothing` for the elements
that stay fixed: `η = (nothing, (0.2, 0.4))`; [`fit`](@ref) then names the element `(:η, 2)`. [`fit`](@ref) turns it
into a [`FittedChebyshevProxy`](@ref), the method that `pricer` accepts.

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

valid_bounds(bounds) = bounds isa Tuple{Real, Real} && isfinite(bounds[1]) && isfinite(bounds[2]) && bounds[1] < bounds[2]
valid_element_bounds(bounds) = bounds isa Tuple && any(!isnothing, bounds) && all(b -> isnothing(b) || valid_bounds(b), bounds)

function check_method_settings(box::NamedTuple, tol, mindegree, maxdegree, plateau, nvalidation)
    haskey(box, LOGMONEYNESS) || throw(ArgumentError("the box needs the bounds of the log-moneyness log(K / F): add `$LOGMONEYNESS = (lower, upper)`"))
    for (name, bounds) in pairs(box)
        valid_bounds(bounds) || (name !== LOGMONEYNESS && valid_element_bounds(bounds)) || throw(ArgumentError("the bounds of $name must be a tuple (lower, upper) of finite numbers with lower < upper, or for a tuple parameter one such tuple or `nothing` per element, not $bounds"))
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
struct FittedChebyshevProxy{Params, M <: BaseProcess, U <: AbstractUnderlying, Z <: AbstractZeroRateCurve, S <: ChebyshevSlice, R} <: AbstractMethod
    model::M
    und::U
    zero_rate::Z
    slices::Vector{S}
    report::Vector{R}
    function FittedChebyshevProxy{Params}(model::M, und::U, zero_rate::Z, slices::Vector{S}, report::Vector{R}) where {Params, M, U, Z, S, R}
        return new{Params, M, U, Z, S, R}(model, und, zero_rate, slices, report)
    end
end

## The dimensions of the proxy: a scalar parameter by its name in get_parameters, `:σ`, or the element i of a tuple
## parameter, `(:η, i)`. Read from and written into the NamedTuple of get_parameters, never from the fields of the model.

parameter_key(name::Symbol) = name
parameter_key(name::AbstractString) = Symbol(name)
parameter_key(key::Tuple{Union{Symbol, AbstractString}, Integer}) = (Symbol(key[1]), Int(key[2]))
parameter_key(key) = throw(ArgumentError("a dimension of the proxy is a parameter name, :σ, or an element of a tuple parameter, (:η, 2) (params = ((:η, 2),) for that element alone), not $(repr(key))"))

parameter_value(values::NamedTuple, name::Symbol) = getfield(values, name)
parameter_value(values::NamedTuple, key::Tuple{Symbol, Int}) = getfield(values, key[1])[key[2]]

with_parameter(values::NamedTuple, name::Symbol, x) = merge(values, NamedTuple{(name,)}((x,)))
with_parameter(values::NamedTuple, key::Tuple{Symbol, Int}, x) = with_parameter(values, key[1], Base.setindex(getfield(values, key[1]), x, key[2]))
with_parameters(values::NamedTuple, ::Tuple{}, ::Tuple{}) = values
with_parameters(values::NamedTuple, keys::Tuple, θ::Tuple) = with_parameters(with_parameter(values, first(keys), first(θ)), Base.tail(keys), Base.tail(θ))

parameter_bounds(box::NamedTuple, name::Symbol) = box[name]
parameter_bounds(box::NamedTuple, key::Tuple{Symbol, Int}) = box[key[1]][key[2]]

# The names of the fitted parameters, in the type: reading them from a model by name (FinancialMonteCarlo's NamedTuple
# get_parameters, 0.12) is inferred
fitted_parameters(::FittedChebyshevProxy{Params}) where {Params} = Params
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
    values = FinancialMonteCarlo.get_parameters(model)
    for key in params
        check_parameter_key(method.box, values, nameof(typeof(model)), key)
    end
    return nothing
end

function check_parameter_key(box::NamedTuple, values::NamedTuple, model, name::Symbol)
    name === LOGMONEYNESS && throw(ArgumentError("$LOGMONEYNESS is not a model parameter: it is always a dimension of the proxy"))
    haskey(values, name) || throw(ArgumentError("$model has no parameter $name; its parameters are $(keys(values))"))
    getfield(values, name) isa Number || throw(ArgumentError("the parameter $name of $model is a tuple: name one of its elements, ($(repr(name)), i)"))
    (haskey(box, name) && valid_bounds(box[name])) || throw(ArgumentError("the box has no bounds (lower, upper) for $name"))
    return nothing
end
function check_parameter_key(box::NamedTuple, values::NamedTuple, model, key::Tuple{Symbol, Int})
    name, i = key
    haskey(values, name) || throw(ArgumentError("$model has no parameter $name; its parameters are $(keys(values))"))
    value = getfield(values, name)
    value isa Tuple || throw(ArgumentError("the parameter $name of $model is not a tuple: name it alone, $(repr(name)), not $key"))
    n = length(value)
    1 <= i <= n || throw(ArgumentError("the parameter $name of $model has $n elements: $key is not one of them"))
    (haskey(box, name) && box[name] isa Tuple && length(box[name]) == n && valid_bounds(box[name][i])) || throw(ArgumentError("the box needs `$name = (b1, ..., b$n)`, one (lower, upper) or `nothing` per element of $name, with bounds for the element $i"))
    return nothing
end

function check_maturities(Ts::AbstractVector)
    isempty(Ts) && throw(ArgumentError("T must hold at least one maturity"))
    allunique(Ts) || throw(ArgumentError("repeated maturities in T: $Ts"))
    all(>(0), Ts) || throw(DomainError(Ts, "maturities must be positive"))
    return nothing
end

# The same kind of model, whatever its number types: the same type name, and so for the models it wraps (the inner model
# of a ShiftedProcess), read from the type parameters at compile time
model_type_match(A::DataType, B::DataType) = Base.typename(A) === Base.typename(B) && all(map(wrapped_type_match, Tuple(A.parameters), Tuple(B.parameters)))
wrapped_type_match(a, b) = !(a isa DataType && a <: BaseProcess) || (b isa DataType && model_type_match(a, b))
@generated same_model_type(::Type{A}, ::Type{B}) where {A, B} = model_type_match(A, B)

# The model, underlying and zero rate given to pricer must be those of the fit, except the fitted parameters.
function check_pricing_inputs(proxy::FittedChebyshevProxy, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve)
    same_model_type(typeof(model), typeof(proxy.model)) || throw(ArgumentError("the proxy was fitted on a $(nameof(typeof(proxy.model))), not on a $(nameof(typeof(model)))"))
    given = FinancialMonteCarlo.get_parameters(model)
    fitted = FinancialMonteCarlo.get_parameters(proxy.model)
    keys(given) == keys(fitted) || throw(ArgumentError("the proxy was fitted on a model with the parameters $(keys(fitted)), not $(keys(given))"))
    # map over the tuples, unrolled: the parameters may mix scalars and tuples
    params = fitted_parameters(proxy)
    map((name, g, f) -> check_fixed_parameter(params, name, g, f), keys(given), Tuple(given), Tuple(fitted))
    (und.S0 == proxy.und.S0 && dividend(und) == dividend(proxy.und)) || throw(ArgumentError("the underlying must be the one of the fit, $(proxy.und)"))
    zero_rate.r == proxy.zero_rate.r || throw(ArgumentError("the zero rate must be the one of the fit, $(proxy.zero_rate)"))
    return nothing
end

# A parameter that is not a dimension of the proxy (for a tuple, each element that is not one) keeps its fitted value
function check_fixed_parameter(params::Tuple, name::Symbol, given, fitted)
    name in params && return nothing
    given == fitted && return nothing
    if given isa Tuple && fitted isa Tuple && length(given) == length(fitted)
        for i in eachindex(given, fitted)
            ((name, i) in params || given[i] == fitted[i]) || throw(ArgumentError("the element $i of $name is not a dimension of the proxy: it must stay at its fitted value $(fitted[i]), not $(given[i])"))
        end
        return nothing
    end
    throw(ArgumentError("the parameter $name is not a dimension of the proxy: it must stay at its fitted value $fitted, not $given"))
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
ChainRulesCore.@non_differentiable check_parameter_key(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_fixed_parameter(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_maturities(::Any)
ChainRulesCore.@non_differentiable check_pricing_inputs(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable slice_index(::Any, ::Any)
ChainRulesCore.@non_differentiable check_box(::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_lengths(::Any, ::Any)
