# The benchmark suite, `SUITE`: the fit of a proxy, its prices and their gradients next to the inner pricer that it replaces.
# AirspeedVelocity.jl compares it with main on every pull request (Benchmark.yml).
using BenchmarkTools, FinancialChebyshev, FinancialMonteCarlo, FinancialFFT, FinancialClosedForms, ForwardDiff, Zygote, Mooncake
using FinancialMonteCarlo: EuropeanOptionSmile
# one second per benchmark, set before the suite is built: each benchmark copies the parameters when it is created
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 1.0

const SUITE = BenchmarkGroup()

const und, rate = Underlying(100.0, 0.01), ZeroRate(0.02)
const strikes = collect(range(75.0, 125.0; length = 12))
const smile = EuropeanOptionSmile(1.0, strikes, strikes .>= 100.0)
# name => (model of the parameters of the proxy, their values, inner method, box): one parameter on a closed form and on a seeded Monte
# Carlo, two on a Fourier series
const CASES = ("BlackScholes, closed form" => (x -> BlackScholesProcess(x[1]), [0.2], AnalyticMethod(), (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))), "BlackScholes, Monte Carlo" => (x -> BlackScholesProcess(x[1]), [0.2], MonteCarloConfiguration(20_000, 1; seed = 0), (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))), "Merton, CosMethod" => (x -> MertonProcess(x[1], x[2], -0.1, 0.2), [0.2, 0.5], CosMethod(256), (σ = (0.1, 0.4), λ = (0.1, 1.0), logmoneyness = (-0.5, 0.3))))

for (name, (model_of, x, inner, box)) in CASES
    model = model_of(x)
    method = ChebyshevProxyMethod(inner, box; maxdegree = 16)
    fitted() = init(method, model, und, rate; T = [1.0])
    plan = fitted()
    SUITE[name]["fit of a maturity"] = @benchmarkable $fitted()
    SUITE[name]["smile, inner pricer"] = @benchmarkable pricer($model, $und, $rate, $inner, $smile)
    SUITE[name]["smile, proxy"] = @benchmarkable solve($plan, $smile)
    # a step of a calibration: other parameters under the same smile
    total(y) = sum(solve(with_model(plan, model_of(y)), smile))
    SUITE[name]["smile, other parameters"] = @benchmarkable $total($x)
    SUITE[name]["gradient, ForwardDiff"] = @benchmarkable ForwardDiff.gradient($total, $x)
    SUITE[name]["gradient, Zygote"] = @benchmarkable Zygote.gradient($total, $x)
    cache = Mooncake.prepare_gradient_cache(total, x)
    SUITE[name]["gradient, Mooncake"] = @benchmarkable Mooncake.value_and_gradient!!($cache, $total, $x)
end
