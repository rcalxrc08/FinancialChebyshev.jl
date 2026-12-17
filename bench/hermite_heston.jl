# Extension of bench/hermite_prototype.jl for rcalxrc08/FinancialChebyshev.jl#3 to 2 and 3 parameter dimensions.
# Measurement only, nothing here is shipped. Heston with FinancialFFT CosMethod(512) as inner pricer; the parameters of the
# box are (σ₀, ρ) and (σ₀, ρ, κ), the others fixed; the log-moneyness dimension is a plain Chebyshev interpolant (its nodes
# are free: one smile call), as in `fit`. Run in an environment with FinancialChebyshev, FinancialMonteCarlo, FinancialFFT,
# FinancialToolbox, ForwardDiff, FastChebInterp:
#     julia --project=<env> bench/hermite_heston.jl
#
# k = 0: tensor Chebyshev interpolant on N^d nodes (Chebyshev extrema, N per parameter).
# k = 1: at the same N^d nodes, one smile call with a ForwardDiff Dual carrying the d partials gives the prices and their
# gradient in all the parameters. The interpolant matching values and gradient (no mixed derivatives) in the space
#     g = a + Σ_i ω(x_i) b_i,   a, b_i in P_{N-1} ⊗ ... ⊗ P_{N-1},   ω(x) = Π_j (x - x_j)
# (dimension (d + 1) N^d = the number of conditions, unisolvent: at the nodes g = a, ∂_i g = a_i + ω'(x_i) b_i) is explicit:
#     a = I[f],   b_i = I[(f_i - ∂_i I[f]) / ω'(x_i)],   I = tensor Lagrange interpolation at the nodes.
# For d = 1 this is the Hermite polynomial of degree 2N - 1 of bench/hermite_prototype.jl.
# Errors against the inner pricer at random parameters (seeded): max price error (calls and puts, at log-moneyness halfway
# between the nodes) and implied-vol error (calls, vega >= S0/100, blsimpv). Targets: 1e-6 price, 1 bp = 1e-4 vol.
using FinancialMonteCarlo, FinancialFFT, FinancialToolbox, ForwardDiff, FastChebInterp, FinancialChebyshev
using FinancialMonteCarlo: EuropeanOptionSmile
using Random, Printf, LinearAlgebra

const S0, r, q, T = 100.0, 0.02, 0.01, 1.0
const und, rf = Underlying(S0, q), ZeroRate(r)
const F = S0 * exp((r - q) * T)
const mlo, mhi = -0.5, 0.3
const NK = 64
const PRICE_TOL, VOL_TOL = 1e-6, 1e-4
const COS = CosMethod(512)
const BASE = HestonProcess(0.3, 0.2, 0.0, 2.0, -0.5, 0.04)    # σ (vol of vol), σ₀, λ, κ, ρ, θ: the fixed values
const BOX = (σ₀ = (0.1, 0.4), ρ = (-0.9, -0.1), κ = (1.0, 4.0))
const STRIKES = F .* exp.(chebpoints(NK, mlo, mhi))
const SMILE = EuropeanOptionSmile(T, vcat(STRIKES, STRIKES), vcat(fill(true, NK + 1), fill(false, NK + 1)))

struct Tag end

node_model(names, θ) = FinancialMonteCarlo.set_parameters!(BASE, NamedTuple{names}(θ))
smile_at(names, θ) = collect(pricer(node_model(names, θ), und, rf, COS, SMILE))

# values and (k = 1) gradient of the smile at the parameters θ, one call
function node_data(names, θ, k)
    d = length(names)
    k == 0 && return smile_at(names, θ), nothing
    x = ntuple(i -> ForwardDiff.Dual{Tag}(θ[i], ForwardDiff.Partials(ntuple(j -> j == i ? 1.0 : 0.0, d))), d)
    y = smile_at(names, x)
    return ForwardDiff.value.(y), [ForwardDiff.partials.(y, i) for i = 1:d]
end

# 1D ingredients on the Chebyshev extrema x_i = cos(iπ/n), n = N - 1
function cheb_nodes(N)
    n = N - 1
    x = [cospi(i / n) for i = 0:n]
    w = [(-1.0)^i * (i == 0 || i == n ? 0.5 : 1.0) for i = 0:n]
    D = zeros(N, N)
    for i = 1:N, j = 1:N
        i == j || (D[i, j] = (w[j] / w[i]) / (x[i] - x[j]))
    end
    for i = 1:N
        D[i, i] = -sum(D[i, j] for j = 1:N if j != i)
    end
    ωp = [prod(x[i] - x[j] for j = 1:N if j != i) for i = 1:N]
    return (x = x, w = w, D = D, ωp = ωp)
end

lagrange(c, p) = begin
    ℓ = c.w ./ (p .- c.x)
    j = findfirst(==(p), c.x)
    isnothing(j) ? ℓ ./ sum(ℓ) : (e = zeros(length(c.x)); e[j] = 1.0; e)
end
omega(c, p) = prod(p .- c.x)

# Fit: nodes, data, and for k = 1 the coefficients b_i. Arrays are (N, ..., N, 2(NK + 1)).
function fit_tensor(names, k, N)
    d = length(names)
    c = cheb_nodes(N)
    lo = [BOX[n][1] for n in names]; hi = [BOX[n][2] for n in names]; h = (hi .- lo) ./ 2
    ncomp = 2 * (NK + 1)
    Fv = zeros(ntuple(_ -> N, d)..., ncomp)
    G = k == 1 ? [zeros(ntuple(_ -> N, d)..., ncomp) for _ = 1:d] : nothing
    for I in CartesianIndices(ntuple(_ -> N, d))
        θ = ntuple(i -> lo[i] + (c.x[I[i]] + 1) * h[i], d)
        v, g = node_data(names, θ, k)
        Fv[Tuple(I)..., :] = v
        k == 1 && for i = 1:d
            G[i][Tuple(I)..., :] = g[i] .* h[i]       # d/dx = h d/dθ
        end
    end
    B = nothing
    if k == 1
        B = [similar(Fv) for _ = 1:d]
        for i = 1:d
            pre = N^(i - 1); post = N^(d - i) * ncomp
            Fr = reshape(Fv, pre, N, post); Gr = reshape(G[i], pre, N, post); Br = reshape(B[i], pre, N, post)
            for b = 1:post, a = 1:pre, j = 1:N
                s = 0.0
                @inbounds for m = 1:N
                    s += c.D[j, m] * Fr[a, m, b]
                end
                @inbounds Br[a, j, b] = (Gr[a, j, b] - s) / c.ωp[j]
            end
        end
    end
    return (names = names, k = k, N = N, c = c, lo = lo, hi = hi, F = Fv, B = B)
end

# Σ_ν T_ν Π_l ℓ_l[ν_l] over the first d dimensions of T (N, ..., N, ncomp), as a vector over the components
function contract_all(T::AbstractArray, ls, N, ncomp)
    d = length(ls)
    M = reshape(T, N, :)
    for l = 1:d
        M = l == d ? ls[l]' * M : reshape(ls[l]' * M, N^(d - l), ncomp)
        l < d && (M = reshape(M, N, :))
    end
    return vec(M)
end

function evaluate(fit, θ)
    d = length(fit.names); N = fit.N; ncomp = 2 * (NK + 1)
    x = [2 * (θ[i] - fit.lo[i]) / (fit.hi[i] - fit.lo[i]) - 1 for i = 1:d]
    ls = [lagrange(fit.c, x[i]) for i = 1:d]
    vals = contract_all(fit.F, ls, N, ncomp)
    if fit.k == 1
        for i = 1:d
            vals .+= omega(fit.c, x[i]) .* contract_all(fit.B[i], ls, N, ncomp)
        end
    end
    ks = [mlo + (1 + cospi((2j + 1) / (2NK))) * (mhi - mlo) / 2 for j = 0:(NK-1)]
    calls = chebinterp(vals[1:(NK+1)], mlo, mhi; tol = 0)
    puts = chebinterp(vals[(NK+2):end], mlo, mhi; tol = 0)
    return calls.(ks), puts.(ks)
end

safe_impv(K, price, d) =
    try
        v = blsimpv(S0, K, r, T, price, d, true)
        isfinite(v) && v > 0 ? v : NaN
    catch
        NaN
    end

function reference(names, nval)
    rng = MersenneTwister(0)
    θv = [ntuple(i -> BOX[names[i]][1] + rand(rng) * (BOX[names[i]][2] - BOX[names[i]][1]), length(names)) for _ = 1:nval]
    ks = [mlo + (1 + cospi((2j + 1) / (2NK))) * (mhi - mlo) / 2 for j = 0:(NK-1)]
    strikes = F .* exp.(ks)
    sm = EuropeanOptionSmile(T, vcat(strikes, strikes), vcat(fill(true, NK), fill(false, NK)))
    refs = [collect(pricer(node_model(names, θ), und, rf, COS, sm)) for θ in θv]
    return (θv = θv, strikes = strikes, refs = refs)
end

function errors(fit, ref)
    price_error, vol_error = 0.0, 0.0
    for (θ, y) in zip(ref.θv, ref.refs)
        cprx, pprx = evaluate(fit, θ)
        price_error = max(price_error, maximum(abs, cprx .- y[1:NK]), maximum(abs, pprx .- y[(NK+1):end]))
        for j = 1:NK
            σref = safe_impv(ref.strikes[j], y[j], q)
            isnan(σref) && continue
            blsvega(S0, ref.strikes[j], r, T, σref, q) >= S0 / 100 || continue
            σp = safe_impv(ref.strikes[j], cprx[j], q)
            vol_error = max(vol_error, isnan(σp) ? Inf : abs(σp - σref))
        end
    end
    return price_error, vol_error
end

# one node call, best of a few, at the centre of the box
function node_time(names, k; reps = 20)
    θ = ntuple(i -> sum(BOX[names[i]]) / 2, length(names))
    node_data(names, θ, k)
    return minimum([(@elapsed node_data(names, θ, k)) for _ = 1:reps])
end

function settled(errs, tol)
    best = nothing
    for n in sort(collect(keys(errs)); rev = true)
        errs[n] < tol ? (best = n) : break
    end
    return best
end

function run_case(names, ks, Nmax, nval)
    println("\n== parameters $(names), $(nval) validation points ==")
    ref = reference(names, nval)
    t0 = node_time(names, 0)
    rows = []
    for k in ks
        ratio = node_time(names, k) / t0
        pe, ve, ft = Dict{Int, Float64}(), Dict{Int, Float64}(), Dict{Int, Float64}()
        for N in 2:Nmax
            fit_tensor(names, k, N)    # warm
            ft[N] = @elapsed (f = fit_tensor(names, k, N))
            pe[N], ve[N] = errors(f, ref)
            @printf("  k=%d N=%2d (%d nodes)  price %.2e  vol %.2e  fit %.2fs\n", k, N, N^length(names), pe[N], ve[N], ft[N])
            N >= 5 && all(pe[m] < PRICE_TOL / 10 && ve[m] < VOL_TOL / 10 for m in (N-2):N) && break
        end
        push!(rows, (k = k, ratio = ratio, t0 = t0, pe = pe, ve = ve, ft = ft))
    end
    return rows
end

function report(names, rows)
    d = length(names)
    println("\n### Heston/COS(512), parameters $(names)\n")
    println("(plain smile call $(round(1000 * rows[1].t0; digits = 3)) ms)\n")
    println("| k | cost of one node call (plain) | N per parameter | nodes = inner calls (price ≤ 1e-6) | cost (plain eq.) | fit time (s) | N | nodes = inner calls (vol ≤ 1 bp) | cost (plain eq.) | fit time (s) | best price err | best vol err |")
    println("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for row in rows
        np, nv = settled(row.pe, PRICE_TOL), settled(row.ve, VOL_TOL)
        cell(N) = isnothing(N) ? ("not reached", "-", "-", "-") : (string(N), string(N^d), @sprintf("%.1f", N^d * row.ratio), @sprintf("%.2f", row.ft[N]))
        a, b = cell(np), cell(nv)
        @printf("| %d | %.2f | %s | %s | %s | %s | %s | %s | %s | %s | %.1e | %.1e |\n", row.k, row.ratio, a[1], a[2], a[3], a[4], b[1], b[2], b[3], b[4], minimum(values(row.pe)), minimum(values(row.ve)))
    end
end

rows2 = run_case((:σ₀, :ρ), 0:1, 30, 300)
rows3 = run_case((:σ₀, :ρ, :κ), 0:1, 20, 300)
report((:σ₀, :ρ), rows2)
report((:σ₀, :ρ, :κ), rows3)
