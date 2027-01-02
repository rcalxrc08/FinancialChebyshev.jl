# The benchmark suite, `SUITE`: the fit of a proxy, its prices and their gradients. AirspeedVelocity.jl compares it with main on every pull request
# (Benchmark.yml). A row for each path of the package: how a row is chosen is in benchmark/CONTEXT.md.
using BenchmarkTools, FinancialChebyshev, FinancialMonteCarlo, FinancialFFT, FinancialClosedForms, ForwardDiff, Zygote, Mooncake
using FinancialMonteCarlo: EuropeanOptionSmile
# one second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 1.0

const SUITE = BenchmarkGroup()

market(F) = (Underlying(F(100), F(0.01)), ZeroRate(F(0.02)))
smile(F) = (K = collect(range(F(75), F(125); length = 12)); EuropeanOptionSmile(F(1), K, K .>= 100))
const BLACK_SCHOLES_BOX = (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))
const MERTON_BOX = (σ = (0.1, 0.4), λ = (0.1, 1.0), logmoneyness = (-0.5, 0.3))
black_scholes(x) = BlackScholesProcess(x[1])
merton(x) = MertonProcess(x[1], x[2], oftype(x[1], -0.1), oftype(x[1], 0.2))

# The fit, on each kind of inner method
for (name, model, inner, box) in (("closed form", black_scholes([0.2]), AnalyticMethod(), BLACK_SCHOLES_BOX), ("Monte Carlo", black_scholes([0.2]), MonteCarloConfiguration(20_000, 1; seed = 0), BLACK_SCHOLES_BOX), ("CosMethod", merton([0.2, 0.5]), CosMethod(256), MERTON_BOX))
    SUITE["fit of a maturity"][name] = @benchmarkable init($(ChebyshevProxyMethod(inner, box; maxdegree = 16)), $model, $(market(Float64))...; T = [1.0])
end

# The proxy, by its number of parameters: whatever it was fitted on, it does the same work. The price of the inner method is what it replaces
for (name, model_of, x, inner, box, types) in (("one parameter", black_scholes, [0.2], AnalyticMethod(), BLACK_SCHOLES_BOX, (Float64,)), ("two parameters", merton, [0.2, 0.5], CosMethod(256), MERTON_BOX, (Float64, Float32))), F in types
    y, option = F.(x), smile(F)
    plan = init(ChebyshevProxyMethod(inner, box; maxdegree = 16), model_of(y), market(F)...; T = F[1])
    # a step of a calibration: other parameters under the same smile
    total(y) = sum(solve(with_model(plan, model_of(y)), option))
    group = SUITE["$name, $F"]
    group["smile"] = @benchmarkable solve($plan, $option)
    group["smile, other parameters"] = @benchmarkable $total($y)
    group["gradient, ForwardDiff"] = @benchmarkable ForwardDiff.gradient($total, $y)
    F == Float64 || continue
    group["smile, inner method"] = @benchmarkable pricer($(model_of(y)), $(market(F))..., $inner, $option)
    group["gradient, Zygote"] = @benchmarkable Zygote.gradient($total, $y)
    group["gradient, Mooncake"] = @benchmarkable Mooncake.value_and_gradient!!($(Mooncake.prepare_gradient_cache(total, y)), $total, $y)
end
