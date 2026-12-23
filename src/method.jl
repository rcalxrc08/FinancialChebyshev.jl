# The method: ChebyshevProxyMethod (the settings, the inner pricer and the box), what its plan keeps (ChebyshevFits: one
# interpolant per maturity), and the validations, each a named @non_differentiable function.

"Name of the log-moneyness `log(K / F)` in the box of a [`ChebyshevProxyMethod`](@ref), `F` the forward."
const LOGMONEYNESS = :logmoneyness

"""
    ChebyshevProxyMethod(inner, box; params = every dimension of the box, tol = nothing, mindegree = 8, maxdegree = 32, plateau = 4, vega_threshold = nothing, nvalidation = 4)

A Chebyshev proxy of the pricing method `inner` (a `MonteCarloConfiguration`, a FinancialFFT or VibratoMonteCarlo
method, ...) over `box`, a `NamedTuple` of `(lower, upper)` bounds: one entry per model parameter that the proxy may
vary and one for the log-moneyness `log(K / F)`, `F` the forward, named `logmoneyness`. For instance
`(σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))`. The names are those of `FinancialMonteCarlo.get_parameters` of the
model (a `ShiftedProcess` adds its shift `α` to those of its inner model). A tuple parameter (the volatilities `η` or the
weights `λ` of a `LogNormalMixture`) takes a tuple of bounds with one entry per element, `nothing` for the elements
that stay fixed: `η = (nothing, (0.2, 0.4))`.

It prices through a plan of FinancialMonteCarlo: [`init`](@ref) fits the interpolants, `solve` evaluates them.

# Keywords
- `params`: the dimensions of the proxy, when they are not all those of the box in its order: a tuple of parameter names,
  `(:σ,)`, and of elements of tuple parameters, `((:η, 2), :α)`. The other parameters stay at the values of the model
  given to [`init`](@ref).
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
struct ChebyshevProxyMethod{Params, M <: AbstractMethod, B <: NamedTuple, R, D1, D2, P <: Real, V} <: AbstractMethod
    inner::M
    box::B
    tol::R
    mindegree::D1
    maxdegree::D2
    plateau::P
    vega_threshold::V
    nvalidation::Int
    function ChebyshevProxyMethod(inner::M, box::B; params = box_dimensions(box), tol::R = nothing, mindegree::D1 = 8, maxdegree::D2 = 32, plateau::P = 4, vega_threshold::V = nothing, nvalidation::Integer = 4) where {M <: AbstractMethod, B <: NamedTuple, R <: Union{Nothing, Real}, D1 <: Union{Integer, Tuple{Vararg{Integer}}}, D2 <: Union{Integer, Tuple{Vararg{Integer}}}, P <: Real, V <: Union{Nothing, Real}}
        check_method_settings(box, tol, mindegree, maxdegree, plateau, nvalidation)
        check_inner(inner)
        Params = map(parameter_key, Tuple(params))
        check_dimensions(box, Params)
        return new{Params, M, B, R, D1, D2, P, V}(inner, box, tol, mindegree, maxdegree, plateau, vega_threshold, Int(nvalidation))
    end
end

# The dimensions of the proxy, in the type: reading them from a model by name (FinancialMonteCarlo's NamedTuple
# get_parameters, 0.12) is inferred
proxy_dimensions(::ChebyshevProxyMethod{Params}) where {Params} = Params

# Every dimension with bounds in the box, in its order, the log-moneyness left out: `:σ`, or `(:η, i)` for the elements of
# a tuple parameter that have bounds.
box_dimensions(box::NamedTuple) = reduce((dims, name) -> (dims..., bounded_dimensions(name, box[name])...), filter(!=(LOGMONEYNESS), keys(box)); init = ())
bounded_dimensions(name::Symbol, bounds) = (name,)
bounded_dimensions(name::Symbol, bounds::Tuple{Vararg{Union{Nothing, Tuple}}}) = Tuple((name, i) for i in eachindex(bounds) if !isnothing(bounds[i]))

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
# puts do not), and what pricing needs next to them. Everything in one floating point type FT. A constant for every AD
# back-end, as the structure that holds it.
struct ChebyshevSlice{FT <: AbstractFloat, N, d} <: AbstractPlanStructure
    T::FT                          # the maturity
    call::ChebPoly{N, FT, FT}      # FastChebInterp interpolant of the call price, the log-moneyness last
    put::ChebPoly{N, FT, FT}       # same for the put
    dcall::NTuple{d, Array{FT, N}} # coefficients of the derivative of `call` along each parameter dimension (unit coordinates)
    dput::NTuple{d, Array{FT, N}}  # same for `put`
    carried_spot::FT               # S0 exp(-∫d) of the market of the fit, the scale of its prices (market_scale)
end

# The report of one maturity: a NamedTuple of one type for every maturity
fit_report_type(::Type{FT}, ::P, ::Val{N}) where {FT, P, N} = NamedTuple{(:T, :params, :degrees, :status, :trailing, :floor, :tol, :calls, :nodes, :price_error, :vol_error, :vega_threshold, :vega_points, :vol_failures), Tuple{FT, P, NTuple{N, Int}, NTuple{N, Symbol}, NTuple{N, FT}, FT, FT, Int, Int, FT, FT, FT, Int, Int}}

# The interpolants fitted so far, in the order of the fits
mutable struct FittedSlices{sliceType <: ChebyshevSlice}
    @atomic slices::Vector{sliceType}
end

# What the plan of a ChebyshevProxyMethod keeps (FinancialMonteCarlo.jl#94): the inner method set up on the model and the
# market of init, and the interpolants, one per maturity, fitted on that market at the first payoff that needs them (or by
# init). A constant for every AD back-end (AbstractPlanStructure); immutable, because Mooncake does not read the inner plan
# from a mutable struct without a tangent. The smiles of a plan may be priced by several threads: a
# fit takes the lock and replaces the vector of the slices by a longer one, never writes into it, so that pricing reads it
# without the lock (a lock and a Dict cost as much as the price of an option).
struct ChebyshevFits{FT <: AbstractFloat, sliceType <: ChebyshevSlice{FT}, innerType <: PricingPlan, reportType <: NamedTuple} <: AbstractPlanStructure
    inner::innerType
    fitted::FittedSlices{sliceType}
    reports::Vector{reportType}   # in the order of the fits
    lock::ReentrantLock
end
Base.show(io::IO, structure::ChebyshevFits) = print(io, "ChebyshevFits of ", nameof(typeof(structure.inner.model)), ", maturities ", [report.T for report in structure.reports])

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

# The proxy is evaluated on the CPU, on one thread.
FinancialMonteCarlo.execution_mode(::ChebyshevProxyMethod) = SerialMode()

# Whether the price of a European option of the model is S0 exp(-∫d) times a function of the parameters, of K / F and of
# the maturity: S_T = F M_T, with a law of M_T that does not depend on the market. One fit then serves every spot and
# curves. Not Bachelier (its volatility is in units of the price); false for a model unknown here.
scales_with_forward(::BaseProcess) = false
scales_with_forward(::Union{BlackScholesProcess, HestonProcess, MertonProcess, KouProcess, VarianceGammaProcess, NormalInverseGaussianProcess, LogNormalMixture}) = true
scales_with_forward(model::ShiftedProcess) = scales_with_forward(model.model)

## Validations (not differentiated, #43 of FinancialCalibrator: named functions, no closures)

# A Monte Carlo inner method must use the same random numbers at every node (FinancialCalibrator.jl#71 report, §3).
check_inner(::AbstractMethod) = nothing
function check_inner(inner::MonteCarloConfiguration)
    inner.reseed && return nothing
    throw(ArgumentError("the inner MonteCarloConfiguration has reseed = false: every node would see new random numbers, so the price would be white noise along the parameters, the Chebyshev coefficients would not decay and the proxy would be worse than a single Monte Carlo price. Build it with reseed = true (the default)"))
end
check_inner(inner::ChebyshevProxyMethod) = throw(ArgumentError("the inner method of a ChebyshevProxyMethod cannot be another proxy"))

# The dimensions against the box: at least one, each with its bounds
function check_dimensions(box::NamedTuple, params::Tuple)
    isempty(params) && throw(ArgumentError("the proxy needs at least one model parameter with bounds in the box"))
    allunique(params) || throw(ArgumentError("params has repeated names: $params"))
    foreach(key -> check_dimension(box, key), params)
    return nothing
end
function check_dimension(box::NamedTuple, name::Symbol)
    name === LOGMONEYNESS && throw(ArgumentError("$LOGMONEYNESS is not a model parameter: it is always a dimension of the proxy"))
    (haskey(box, name) && valid_bounds(box[name])) || throw(ArgumentError("the box has no bounds (lower, upper) for $name; an element of a tuple parameter is named ($(repr(name)), i)"))
    return nothing
end
function check_dimension(box::NamedTuple, key::Tuple{Symbol, Int})
    name, i = key
    (haskey(box, name) && box[name] isa Tuple && !valid_bounds(box[name]) && i in eachindex(box[name]) && !isnothing(box[name][i])) || throw(ArgumentError("the box has no bounds for the element $i of $name: it needs `$name = (b1, b2, ...)`, one (lower, upper) or `nothing` per element"))
    return nothing
end

# The dimensions against the parameters of the model
function check_model_parameters(method::ChebyshevProxyMethod, model::BaseProcess)
    values = FinancialMonteCarlo.get_parameters(model)
    foreach(key -> check_parameter_key(method.box, values, nameof(typeof(model)), key), proxy_dimensions(method))
    return nothing
end

function check_parameter_key(box::NamedTuple, values::NamedTuple, model, name::Symbol)
    haskey(values, name) || throw(ArgumentError("$model has no parameter $name; its parameters are $(keys(values))"))
    getfield(values, name) isa Number || throw(ArgumentError("the parameter $name of $model is a tuple: the box needs one (lower, upper) or `nothing` per element, and its dimensions are ($(repr(name)), i)"))
    return nothing
end
function check_parameter_key(box::NamedTuple, values::NamedTuple, model, key::Tuple{Symbol, Int})
    name = first(key)
    haskey(values, name) || throw(ArgumentError("$model has no parameter $name; its parameters are $(keys(values))"))
    value = getfield(values, name)
    value isa Tuple || throw(ArgumentError("the parameter $name of $model is not a tuple: its bounds are one (lower, upper)"))
    length(box[name]) == length(value) || throw(ArgumentError("the parameter $name of $model has $(length(value)) elements and the box $(length(box[name])): one (lower, upper) or `nothing` per element"))
    return nothing
end

function check_maturities(Ts)
    allunique(Ts) || throw(ArgumentError("repeated maturities in T: $Ts"))
    all(>(0), Ts) || throw(DomainError(Ts, "maturities must be positive"))
    return nothing
end

# The same kind of model, whatever its number types: the same type name, and so for the models it wraps (the inner model
# of a ShiftedProcess), read from the type parameters at compile time
model_type_match(A::DataType, B::DataType) = Base.typename(A) === Base.typename(B) && all(map(wrapped_type_match, Tuple(A.parameters), Tuple(B.parameters)))
wrapped_type_match(a, b) = !(a isa DataType && a <: BaseProcess) || (b isa DataType && model_type_match(a, b))
@generated same_model_type(::Type{A}, ::Type{B}) where {A, B} = model_type_match(A, B)

# The model must be of the type set up by init, with the parameters that are not dimensions of the proxy unchanged; the
# market too where the prices do not scale with the forward.
function check_pricing_inputs(method::ChebyshevProxyMethod, plan::PricingPlan, model::BaseProcess, und::AbstractUnderlying, zero_rate::AbstractZeroRateCurve)
    same_model_type(typeof(model), typeof(plan.model)) || throw(ArgumentError("the proxy was fitted on a $(nameof(typeof(plan.model))), not on a $(nameof(typeof(model)))"))
    given = FinancialMonteCarlo.get_parameters(model)
    fitted = FinancialMonteCarlo.get_parameters(plan.model)
    keys(given) == keys(fitted) || throw(ArgumentError("the proxy was fitted on a model with the parameters $(keys(fitted)), not $(keys(given))"))
    # map over the tuples, unrolled: the parameters may mix scalars and tuples
    params = proxy_dimensions(method)
    map((name, g, f) -> check_fixed_parameter(params, name, g, f), keys(given), Tuple(given), Tuple(fitted))
    scales_with_forward(model) && return nothing
    (und.S0 == plan.underlying.S0 && dividend(und) == dividend(plan.underlying)) || throw(ArgumentError("the prices of a $(nameof(typeof(model))) do not scale with the forward: the underlying must be the one given to init, $(plan.underlying)"))
    zero_rate.r == plan.zero_rate.r || throw(ArgumentError("the prices of a $(nameof(typeof(model))) do not scale with the forward: the zero rate must be the one given to init, $(plan.zero_rate)"))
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

# The box check of FinancialCalibrator.jl#71 §6: FastChebInterp throws ArgumentError outside its domain, the design
# asks for a DomainError, raised here before any evaluation. K: a strike or several. Without allocation. The log-moneyness is
# checked in unit coordinates, in [-1, 1], the ones of the evaluation.
function check_box(params::Tuple, slice::ChebyshevSlice, θ::Tuple, K, forward)
    lb, ub = slice.call.lb, slice.call.ub
    for i in eachindex(θ)
        lb[i] <= θ[i] <= ub[i] || throw(DomainError(θ[i], "the parameter $(params[i]) is outside the box [$(lb[i]), $(ub[i])] of the proxy"))
    end
    for strike in K
        x = unit_logmoneyness(strike, forward, lb[end], ub[end])
        -1 <= x <= 1 || throw(DomainError(from_unit(x, lb[end], ub[end]), "the log-moneyness log(K / F) is outside the box [$(lb[end]), $(ub[end])] of the proxy"))
    end
    return nothing
end

# The interpolants are fitted in one floating point type: a dual number in the model or in the market would make the fit
# itself part of the derivative
check_float_type(::Type{<:AbstractFloat}) = nothing
check_float_type(::Type{T}) where {T} = throw(ArgumentError("a Chebyshev proxy is fitted on plain numbers, not on $T: call init outside of the differentiated function and give the differentiated parameters to with_model"))

function check_lengths(a::AbstractVector, b::AbstractVector)
    length(a) == length(b) || throw(DimensionMismatch("lengths $(length(a)) and $(length(b)) differ"))
    return nothing
end

ChainRulesCore.@non_differentiable check_method_settings(::Any, ::Any, ::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_inner(::Any)
ChainRulesCore.@non_differentiable check_dimensions(::Any, ::Any)
ChainRulesCore.@non_differentiable check_model_parameters(::Any, ::Any)
ChainRulesCore.@non_differentiable check_maturities(::Any)
ChainRulesCore.@non_differentiable check_pricing_inputs(::Any, ::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_box(::Any, ::Any, ::Any, ::Any, ::Any)
ChainRulesCore.@non_differentiable check_float_type(::Any)
ChainRulesCore.@non_differentiable check_lengths(::Any, ::Any)
