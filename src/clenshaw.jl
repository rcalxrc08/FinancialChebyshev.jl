# The smile kernel (FinancialChebyshev.jl#1, design choice 4): contract the parameter dimensions of the coefficient tensor
# once at the parameter point, then one 1-D Clenshaw recurrence per strike, O(n) each, instead of a full tensor Clenshaw
# per strike (×3.6 to ×7 on a 12-strike smile in the prototype). It has its own reverse rule. To be merged with
# FinancialFFT's batched Clenshaw sums into one shared kernel later (#5).

# x in [lo, hi] to [-1, 1], and back
@muladd to_unit(x, lo, hi) = (2 * x - (lo + hi)) / (hi - lo)
@muladd from_unit(x, lo, hi) = ((hi - lo) * x + (lo + hi)) / 2
# The log-moneyness log(K / F) of a strike, in unit coordinates
unit_logmoneyness(K, forward, lo, hi) = to_unit(log(K / forward), lo, hi)

"""
    clenshaw(c, x)

`Σ_j c[j + 1] T_j(x)`, the Chebyshev series with coefficients `c` at `x ∈ [-1, 1]`, by the Clenshaw recurrence.
"""
clenshaw(c::AbstractVector, x) = clenshaw(c, 0, length(c), x)
# The same for the n coefficients of the array c after the linear index `offset`, a column of a tensor without a view.
@muladd function clenshaw(c::AbstractArray, offset::Int, n::Int, x)
    checkbounds(c, (offset+1):(offset+n))
    b1 = zero(x * first(c))
    b2 = b1
    # offset + 1, ..., offset + n are indices of c (checkbounds above)
    @inbounds for j = n:-1:2
        b1, b2 = 2 * x * b1 - b2 + c[offset+j], b1
    end
    return @inbounds x * b1 - b2 + c[offset+1]
end

# The series of the call or of the put
clenshaw_pick(vcall::AbstractVector, vput::AbstractVector, x, isCall::Bool) = clenshaw(isCall ? vcall : vput, x)
# The same at every strike, times `scale`, a loop on the contracted coefficients. Zygote has the reverse rule below. The scale
# is applied here: in a broadcast on the result it costs a ForwardDiff gradient 10% more.
function clenshaw_smile(vcall::AbstractVector, vput::AbstractVector, xk::AbstractVector, isCall::AbstractVector{Bool}, scale = true)
    y = Vector{typeof(scale * (zero(eltype(vcall)) * zero(eltype(xk))))}(undef, length(xk))
    # xk and isCall have the same length (check_lengths in the callers); eachindex checks their axes agree with y's
    @inbounds for i in eachindex(y, xk, isCall)
        y[i] = scale * clenshaw_pick(vcall, vput, xk[i], isCall[i])
    end
    return y
end

# Contract the leading dimensions of A, one per element of xs: a 1-D Clenshaw along the first dimension for every
# combination of the others, repeated. The result has the dimension of A that is left (a vector for the smile).
# On linear indices and vectors, no reshape: with one, Enzyme (forward and reverse) asks for runtime activity.
# Reached by ForwardDiff, Mooncake, Enzyme and by the reverse rule below, never traced by Zygote: it may write into its
# result.
contract(A::AbstractArray, xs::Tuple) = contract(A, size(A), xs)
contract(A::AbstractArray, ::Dims, ::Tuple{}) = A
function contract(A::AbstractArray, sz::Dims, xs::Tuple)
    n = first(sz)
    x = first(xs)
    v = Vector{typeof(zero(x * first(A)))}(undef, length(A) ÷ n)
    @inbounds for j in eachindex(v)
        v[j] = clenshaw(A, (j - 1) * n, n, x)
    end
    return contract(v, Base.tail(sz), Base.tail(xs))
end

"""
    chebder(c)

Coefficients of the derivative of the Chebyshev series `c` (in its variable on [-1, 1]), padded with a zero to the
length of `c`.
"""
@muladd function chebder(c::AbstractVector)
    Base.require_one_based_indexing(c)
    n = length(c) - 1
    d = zeros(eltype(c), n + 1)
    n == 0 && return d
    # d and c have n + 1 elements, indexed from 1: d[j + 2] and c[j + 1] are in range for 1 <= j <= n - 1
    @inbounds d[n] = 2 * n * c[n+1]
    @inbounds for j = (n-1):-1:1
        d[j] = 2 * j * c[j+1] + d[j+2]
    end
    @inbounds d[1] /= 2
    return d
end

# The derivative of the tensor series along dimension `dim` (unit coordinates): same size as the coefficients.
chebder_dim(coefs::AbstractArray, dim::Integer) = mapslices(chebder, coefs; dims = dim)

"""
    smile_values(slice, xθ, xk, isCall, scale = true)

`scale` times the interpolant of `slice` at the parameters `xθ` (a tuple, unit coordinates) for every log-moneyness of `xk` (unit
coordinates), the call or the put one according to `isCall`: the parameter dimensions are contracted once, then one
1-D Clenshaw per strike.
"""
function smile_values(slice::ChebyshevSlice, xθ::Tuple, xk::AbstractVector, isCall::AbstractVector{Bool}, scale = true)
    check_lengths(xk, isCall)
    vcall = contract(slice.call.coefs, xθ)
    vput = contract(slice.put.coefs, xθ)
    return clenshaw_smile(vcall, vput, xk, isCall, scale)
end

# Reverse rule: ∂/∂xθ_i from the same contraction of the derivative coefficients along dimension i, ∂/∂xk from the
# derivative of the contracted 1-D series. ForwardDiff goes through the generic code above.
function ChainRulesCore.rrule(::typeof(smile_values), slice::ChebyshevSlice, xθ::Tuple, xk::AbstractVector, isCall::AbstractVector{Bool})
    check_lengths(xk, isCall)
    vcall = contract(slice.call.coefs, xθ)
    vput = contract(slice.put.coefs, xθ)
    y = clenshaw_smile(vcall, vput, xk, isCall)
    project_xk = ProjectTo(xk)
    function smile_values_pullback(Δ)
        Δy = unthunk(Δ)
        check_lengths(xk, Δy)
        dθ = map((dc, dp) -> smile_dot(contract(dc, xθ), contract(dp, xθ), xk, isCall, Δy), slice.dcall, slice.dput)
        dxk = Δy .* clenshaw_smile(chebder(vcall), chebder(vput), xk, isCall)
        return NoTangent(), NoTangent(), Tangent{typeof(xθ)}(dθ...), project_xk(dxk), NoTangent()
    end
    return y, smile_values_pullback
end

# Σ_s Δy[s] (call or put series at xk[s])
@muladd function smile_dot(vcall::AbstractVector, vput::AbstractVector, xk::AbstractVector, isCall::AbstractVector{Bool}, Δy::AbstractVector)
    s = zero(first(Δy) * first(vcall))
    # xk, isCall and Δy have the same length (check_lengths in the callers); eachindex checks their axes agree
    @inbounds for i in eachindex(xk, isCall, Δy)
        s = Δy[i] * clenshaw_pick(vcall, vput, xk[i], isCall[i]) + s
    end
    return s
end
