# Prototype for rcalxrc08/FinancialChebyshev.jl#3: Hermite (derivative-enhanced) fits in the parameter σ.
# Measurement only, nothing here is shipped. Run in an environment with FinancialChebyshev, FinancialMonteCarlo,
# FinancialClosedForms, FinancialToolbox, ForwardDiff, FastChebInterp:
#     julia --project=<env> bench/hermite_prototype.jl
#
# At each Chebyshev node σ_i (n + 1 nodes, extrema points of FastChebInterp) one smile call (calls and puts at the
# log-moneyness Chebyshev nodes) gives the prices and, by ForwardDiff in σ, their first k derivatives. The polynomial in σ
# of degree (k + 1)(n + 1) - 1 matching these conditions is solved in the Chebyshev basis, per log-moneyness node; the
# log-moneyness dimension is a plain Chebyshev interpolant (its nodes are free: one smile call), as in `fit`.
# Errors against the inner pricer at random σ and log-moneyness halfway between the nodes (as `validate` in src/fit.jl):
# max price error (calls and puts) and implied-vol error (calls, vega >= S0/100). Targets: 1e-6 price, 1 bp = 1e-4 vol.
using FinancialMonteCarlo, FinancialClosedForms, FinancialToolbox, ForwardDiff, FastChebInterp, FinancialChebyshev
using FinancialMonteCarlo: EuropeanOptionSmile
using Random, Printf, LinearAlgebra, Statistics

const S0, r, q, T = 100.0, 0.02, 0.01, 1.0
const und, rf = Underlying(S0, q), ZeroRate(r)
const F = S0 * exp((r - q) * T)
const σlo, σhi = 0.1, 0.5
const mlo, mhi = -0.5, 0.3
const NK = 64               # log-moneyness degree (free nodes): large enough not to matter
const NVAL = 100            # validation parameter points
const NMAX = 40             # largest n scanned
const PRICE_TOL, VOL_TOL = 1e-6, 1e-4

struct TagA end
struct TagB end

# One smile (calls then puts) at σ, with derivatives in σ up to order k, by one pass of (nested) forward mode.
smile_at(σ, method, strikes) = pricer(BlackScholesProcess(σ), und, rf, method, EuropeanOptionSmile(T, vcat(strikes, strikes), vcat(fill(true, length(strikes)), fill(false, length(strikes)))))

function node_data(method, σ, strikes, k)
    if k == 0
        return [collect(smile_at(σ, method, strikes))]
    elseif k == 1
        x = ForwardDiff.Dual{TagA}(σ, 1.0)
        y = collect(smile_at(x, method, strikes))
        return [ForwardDiff.value.(y), ForwardDiff.partials.(y, 1)]
    else
        x = ForwardDiff.Dual{TagA}(ForwardDiff.Dual{TagB}(σ, 1.0), ForwardDiff.Dual{TagB}(1.0, 0.0))
        y = collect(smile_at(x, method, strikes))
        v = ForwardDiff.value.(y)
        p = ForwardDiff.partials.(y, 1)
        return [ForwardDiff.value.(v), ForwardDiff.partials.(v, 1), ForwardDiff.partials.(p, 1)]
    end
end

# T_j^{(ρ)}(x0), ρ = 0..k, j = 0..m, from the truncated Taylor series of the recurrence T_{j+1} = 2 (x0 + t) T_j - T_{j-1}
function cheb_derivs(x0, k, m)
    T0 = zeros(BigFloat, k + 1); T0[1] = 1
    T1 = zeros(BigFloat, k + 1); T1[1] = x0; k >= 1 && (T1[2] = 1)
    out = Matrix{BigFloat}(undef, k + 1, m + 1)
    out[:, 1] = T0 .* [factorial(ρ) for ρ = 0:k]
    m >= 1 && (out[:, 2] = T1 .* [factorial(ρ) for ρ = 0:k])
    for j = 2:m
        T2 = similar(T1)
        for s = 1:(k+1)
            T2[s] = 2 * (x0 * T1[s] + (s > 1 ? T1[s-1] : 0)) - T0[s]
        end
        T0, T1 = T1, T2
        out[:, j+1] = T1 .* [factorial(ρ) for ρ = 0:k]
    end
    return out
end

# Hermite system in the Chebyshev basis on [-1, 1]; solved in BigFloat (conditioning), coefficients kept in Float64
function hermite_matrix(n, k)
    m = (k + 1) * (n + 1) - 1
    xs = [cospi(BigFloat(i) / n) for i = 0:n]
    A = Matrix{BigFloat}(undef, m + 1, m + 1)
    for i = 0:n
        D = cheb_derivs(xs[i+1], k, m)
        for ρ = 0:k
            A[i*(k+1)+ρ+1, :] = D[ρ+1, :]
        end
    end
    return lu(A), Float64.(xs)
end

# Prices on the grid of the nodes: the σ nodes (n + 1) and the log-moneyness nodes (NK + 1), calls then puts
function fit_hermite(method, k, n; cache = nothing)
    σs = [σlo + (1 + cospi(i / n)) * (σhi - σlo) / 2 for i = 0:n]
    σs = reverse(σs); σs = [σlo + (σhi - σlo) * (1 + cospi(i / n)) / 2 for i = 0:n]
    ms = chebpoints(NK, mlo, mhi)
    strikes = F .* exp.(ms)
    h = (σhi - σlo) / 2
    data = [node_data(method, σs[i+1], strikes, k) for i = 0:n]    # data[i][ρ+1] vector of 2(NK+1)
    t0 = time()
    fac, _ = hermite_matrix(n, k)
    rhs = Matrix{BigFloat}(undef, (k + 1) * (n + 1), 2 * (NK + 1))
    for i = 0:n, ρ = 0:k
        rhs[i*(k+1)+ρ+1, :] = data[i+1][ρ+1] .* h^ρ    # d/dx = h d/dσ
    end
    coefs = Float64.(fac \ rhs)
    return (n = n, k = k, coefs = coefs, solve_time = time() - t0)
end

# Chebyshev series Σ c_j T_j(x) at unit x, Clenshaw
function clenshaw(c::AbstractVector, x)
    b1 = zero(x) .+ 0.0 * c[1]; b2 = b1
    for j = length(c):-1:2
        b1, b2 = 2 * x * b1 - b2 + c[j], b1
    end
    return x * b1 - b2 + c[1]
end

function evaluate(fitted, σ, mids)
    x = 2 * (σ - σlo) / (σhi - σlo) - 1
    vals = [clenshaw(view(fitted.coefs, :, c), x) for c = 1:size(fitted.coefs, 2)]
    calls = chebinterp(vals[1:(NK+1)], mlo, mhi; tol = 0)
    puts = chebinterp(vals[(NK+2):end], mlo, mhi; tol = 0)
    return calls.(mids), puts.(mids)
end

safe_impv(K, price, d) =
    try
        v = blsimpv(S0, K, r, T, price, d, true)
        isfinite(v) && v > 0 ? v : NaN
    catch
        NaN
    end

# Validation set and references from the inner pricer
function reference(method)
    rng = MersenneTwister(0)
    σv = [σlo + rand(rng) * (σhi - σlo) for _ = 1:NVAL]
    ks = [mlo + (1 + cospi((2j + 1) / (2NK))) * (mhi - mlo) / 2 for j = 0:(NK-1)]
    strikes = F .* exp.(ks)
    refs = [collect(smile_at(σ, method, strikes)) for σ in σv]
    return (σv = σv, ks = ks, strikes = strikes, refs = refs)
end

function errors(fitted, ref)
    price_error, vol_error, nv = 0.0, 0.0, 0
    for (σ, y) in zip(ref.σv, ref.refs)
        cprx, pprx = evaluate(fitted, σ, ref.ks)
        price_error = max(price_error, maximum(abs, cprx .- y[1:NK]), maximum(abs, pprx .- y[(NK+1):end]))
        for j = 1:NK
            σref = safe_impv(ref.strikes[j], y[j], q)
            isnan(σref) && continue
            blsvega(S0, ref.strikes[j], r, T, σref, q) >= S0 / 100 || continue
            σp = safe_impv(ref.strikes[j], cprx[j], q)
            vol_error = max(vol_error, isnan(σp) ? Inf : abs(σp - σref)); nv += 1
        end
    end
    return price_error, vol_error
end

# Wall time of one node evaluation (best of a few), for the cost of a derivative call in plain-call equivalents
function node_time(method, k; reps = 3)
    strikes = F .* exp.(chebpoints(NK, mlo, mhi))
    node_data(method, 0.3, strikes, k)
    return minimum([(@elapsed node_data(method, 0.3, strikes, k)) for _ = 1:reps])
end

# smallest n from which the criterion holds for every larger n scanned
function settled(errs, tol)
    ns = sort(collect(keys(errs)))
    best = nothing
    for n in reverse(ns)
        errs[n] < tol ? (best = n) : break
    end
    return best
end

function run_case(name, method, ks)
    println("\n== $name ==")
    ref = reference(method)
    rows = []
    for k in ks
        tn = node_time(method, k)
        t1 = node_time(method, 0)
        pe, ve, ft = Dict{Int, Float64}(), Dict{Int, Float64}(), Dict{Int, Float64}()
        for n in 1:NMAX
            fit_hermite(method, k, n)    # (first pass warms up on n = 1)
            ft[n] = @elapsed (f = fit_hermite(method, k, n))
            pe[n], ve[n] = errors(f, ref)
            @printf("  k=%d n=%2d  price %.2e  vol %.2e  fit %.2fs\n", k, n, pe[n], ve[n], ft[n])
            # stop early once both are settled far below the targets
            n >= 4 && all(pe[m] < PRICE_TOL / 10 && ve[m] < VOL_TOL / 10 for m in (n-2):n) && break
        end
        push!(rows, (k = k, ratio = tn / t1, pe = pe, ve = ve, ft = ft))
    end
    return rows
end

function report(name, rows)
    println("\n### $name\n")
    println("| k | σ nodes for 1e-6 price | inner calls | cost (plain-call eq.) | fit time (s) | σ nodes for 1 bp vol | inner calls | cost (plain-call eq.) | fit time (s) | best price err | best vol err |")
    println("|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|")
    for row in rows
        np, nv = settled(row.pe, PRICE_TOL), settled(row.ve, VOL_TOL)
        cell(n) = isnothing(n) ? ("not reached", "-", "-", "-") : (string(n + 1), string(n + 1), @sprintf("%.1f", (n + 1) * row.ratio), @sprintf("%.2f", row.ft[n]))
        a, b = cell(np), cell(nv)
        @printf("| %d | %s | %s | %s | %s | %s | %s | %s | %s | %.1e | %.1e |\n", row.k, a..., b..., minimum(values(row.pe)), minimum(values(row.ve)))
        @printf("|   | (derivative call costs %.2f plain calls) |||||||||| \n", row.ratio)
    end
end

# The package's current fit, tol = 1e-6 (price), for comparison
function current_fit(name, method)
    box = (σ = (σlo, σhi), logmoneyness = (mlo, mhi))
    cm = ChebyshevProxyMethod(method, box; tol = PRICE_TOL, mindegree = 4, maxdegree = (64, NK), nvalidation = NVAL)
    fit(cm, BlackScholesProcess(0.2), und, rf; T = T)   # warm up
    t = @elapsed (proxy = fit(cm, BlackScholesProcess(0.2), und, rf; T = T))
    rep = proxy.report[1]
    println("\ncurrent fit, $name: sigma degree $(rep.degrees[1]) ($(rep.degrees[1] + 1) nodes), inner calls $(rep.calls) (includes $(NVAL) validation), " *
            "status $(rep.status), floor $(rep.floor), price err $(rep.price_error), vol err $(rep.vol_error), fit time $(round(t; digits = 2)) s")
end

# Sanity of the Hermite solve on a known function (exp σ, its derivatives are itself)
let
    for k = 0:2
        n = 4
        fac, _ = hermite_matrix(n, k)
        h = (σhi - σlo) / 2
        rhs = BigFloat[exp(BigFloat(σlo + (σhi - σlo) * (1 + cospi(BigFloat(i) / n)) / 2))^1 * h^ρ for i = 0:n for ρ = 0:k]
        c = Float64.(fac \ rhs)
        x = 0.3
        @printf("sanity k=%d: |hermite - exp| at σ = %.4f: %.2e\n", k, σlo + (x + 1) * h, abs(clenshaw(c, x) - exp(σlo + (x + 1) * h)))
    end
end

bs = AnalyticMethod()
mc = MonteCarloConfiguration(100_000, 1; seed = 1)
rows_cf = run_case("Black-Scholes closed form (AnalyticMethod)", bs, 0:2)
current_fit("closed form", bs)
rows_mc = run_case("Black-Scholes, seeded Monte Carlo (1e5 paths, 1 step)", mc, 0:1)
current_fit("Monte Carlo", mc)
report("Black-Scholes closed form", rows_cf)
report("Black-Scholes seeded Monte Carlo, 1e5 paths", rows_mc)
