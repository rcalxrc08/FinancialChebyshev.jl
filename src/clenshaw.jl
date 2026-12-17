# The smile kernel (FinancialChebyshev.jl#1, design choice 4): contract the parameter dimensions of the coefficient tensor
# once at the parameter point, then one 1-D Clenshaw recurrence per strike, O(n) each, instead of a full tensor Clenshaw
# per strike (×3.6 to ×7 on a 12-strike smile in the prototype). It has its own reverse rule. To be merged with
# FinancialFFT's batched Clenshaw sums into one shared kernel later (#5).

# x in [lo, hi] to [-1, 1]
@muladd to_unit(x, lo, hi) = (2 * x - (lo + hi)) / (hi - lo)

"""
    clenshaw(c, x)

`Σ_j c[j + 1] T_j(x)`, the Chebyshev series with coefficients `c` at `x ∈ [-1, 1]`, by the Clenshaw recurrence.
"""
@muladd function clenshaw(c::AbstractVector, x)
    b1 = zero(x * first(c))
    b2 = b1
    for j = lastindex(c):-1:(firstindex(c)+1)
        b1, b2 = 2 * x * b1 - b2 + c[j], b1
    end
    return x * b1 - b2 + c[firstindex(c)]
end

# Contract the leading dimensions of A, one per element of xs: a 1-D Clenshaw along the first dimension for every
# combination of the others, repeated. The result has the dimensions of A that are left (a vector for the smile).
contract(A::AbstractArray, ::Tuple{}) = A
function contract(A::AbstractArray, xs::Tuple)
    sz = size(A)
    M = reshape(A, first(sz), :)
    x = first(xs)
    v = [clenshaw(view(M, :, j), x) for j in axes(M, 2)]
    return contract(reshape(v, Base.tail(sz)), Base.tail(xs))
end

"""
    chebder(c)

Coefficients of the derivative of the Chebyshev series `c` (in its variable on [-1, 1]), padded with a zero to the
length of `c`.
"""
@muladd function chebder(c::AbstractVector)
    n = length(c) - 1
    d = zeros(eltype(c), n + 1)
    n == 0 && return d
    d[n] = 2 * n * c[n+1]
    for j = (n-1):-1:1
        d[j] = 2 * j * c[j+1] + d[j+2]
    end
    d[1] /= 2
    return d
end

# The derivative of the tensor series along dimension `dim` (unit coordinates): same size as the coefficients.
chebder_dim(coefs::AbstractArray, dim::Integer) = mapslices(chebder, coefs; dims = dim)

"""
    smile_values(slice, xθ, xk, isCall)

The interpolant of `slice` at the parameters `xθ` (a tuple, unit coordinates) for every log-moneyness of `xk` (unit
coordinates), the call or the put one according to `isCall`: the parameter dimensions are contracted once, then one
1-D Clenshaw per strike.
"""
function smile_values(slice::ChebyshevSlice, xθ::Tuple, xk::AbstractVector, isCall::AbstractVector{Bool})
    vcall = contract(slice.call.coefs, xθ)
    vput = contract(slice.put.coefs, xθ)
    return [clenshaw(isCall[s] ? vcall : vput, xk[s]) for s in eachindex(xk, isCall)]
end

# Reverse rule: ∂/∂xθ_i from the same contraction of the derivative coefficients along dimension i, ∂/∂xk from the
# derivative of the contracted 1-D series. ForwardDiff goes through the generic code above.
function ChainRulesCore.rrule(::typeof(smile_values), slice::ChebyshevSlice, xθ::Tuple, xk::AbstractVector, isCall::AbstractVector{Bool})
    vcall = contract(slice.call.coefs, xθ)
    vput = contract(slice.put.coefs, xθ)
    y = [clenshaw(isCall[s] ? vcall : vput, xk[s]) for s in eachindex(xk, isCall)]
    project_xk = ProjectTo(xk)
    function smile_values_pullback(Δ)
        Δy = unthunk(Δ)
        Δcall = Δy .* isCall
        Δput = Δy .* .!isCall
        dθ = map((dc, dp) -> smile_dot(contract(dc, xθ), xk, Δcall) + smile_dot(contract(dp, xθ), xk, Δput), slice.dcall, slice.dput)
        dvcall = chebder(vcall)
        dvput = chebder(vput)
        dxk = [Δy[s] * clenshaw(isCall[s] ? dvcall : dvput, xk[s]) for s in eachindex(xk, Δy)]
        return NoTangent(), NoTangent(), Tangent{typeof(xθ)}(dθ...), project_xk(dxk), NoTangent()
    end
    return y, smile_values_pullback
end

@muladd function smile_dot(v::AbstractVector, xk::AbstractVector, Δy::AbstractVector)
    s = zero(first(Δy) * first(v))
    for i in eachindex(xk, Δy)
        s = Δy[i] * clenshaw(v, xk[i]) + s
    end
    return s
end
