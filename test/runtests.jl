using FinancialChebyshev, FinancialMonteCarlo, FinancialToolbox, Test
using ForwardDiff, Zygote, FiniteDifferences
using FinancialMonteCarlo: EuropeanOptionSmile, set_parameters!

# A closed-form inner method for the tests: FinancialMonteCarlo 0.11 has no closed-form method, and this one isolates
# the interpolation error (FinancialToolbox's blsprice, no hand-written formula).
struct BlsTestMethod <: FinancialMonteCarlo.AbstractMethod end
FinancialMonteCarlo.pricer(m::BlackScholesProcess, und::Underlying, rf::ZeroRate, ::BlsTestMethod, smile::EuropeanOptionSmile) = blsprice.(und.S0, smile.K, rf.r, smile.T, m.σ, und.d, smile.isCall)

const S0, r, d, T = 100.0, 0.02, 0.01, 1.0
const und, rf = Underlying(S0, d), ZeroRate(r)
const F = S0 * exp((r - d) * T)
const box = (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))
const Ks = F .* exp.(range(-0.45, 0.25; length = 12))
const flags = [isodd(i) for i in eachindex(Ks)]
const smile = EuropeanOptionSmile(T, collect(Ks), flags)

fd(f, x) = FiniteDifferences.grad(central_fdm(5, 1), f, x)[1]

@testset "FinancialChebyshev" begin
    @testset "settings" begin
        @test_throws ArgumentError ChebyshevProxyMethod(BlsTestMethod(), (σ = (0.1, 0.5),))
        @test_throws ArgumentError ChebyshevProxyMethod(BlsTestMethod(), (σ = (0.5, 0.1), logmoneyness = (-0.5, 0.3)))
        @test_throws DomainError ChebyshevProxyMethod(BlsTestMethod(), box; tol = -1.0)
        @test_throws DomainError ChebyshevProxyMethod(BlsTestMethod(), box; plateau = 1)
        method = ChebyshevProxyMethod(BlsTestMethod(), box)
        @test_throws ArgumentError fit(method, BlackScholesProcess(0.2), und, rf; params = (:κ,), T = T)
        @test_throws ArgumentError fit(method, BlackScholesProcess(0.2), und, rf; params = (:logmoneyness,), T = T)
        @test_throws ArgumentError fit(method, BlackScholesProcess(0.2), und, rf; T = [T, T])
        @test_throws ArgumentError pricer(BlackScholesProcess(0.2), und, rf, method, EuropeanOption(T, 100.0))
    end

    @testset "kernel" begin
        # Clenshaw against the cosine form of the Chebyshev series, and the derivative coefficients against FD
        c = [0.3, -1.2, 0.7, 0.05, -0.01]
        series(x) = sum(c[j+1] * cos(j * acos(x)) for j = 0:(length(c)-1))
        for x in (-1.0, -0.3, 0.0, 0.42, 1.0)
            @test FinancialChebyshev.clenshaw(c, x) ≈ series(x) atol = 1e-14
        end
        dc = FinancialChebyshev.chebder(c)
        @test FinancialChebyshev.clenshaw(dc, 0.42) ≈ central_fdm(5, 1)(series, 0.42) rtol = 1e-9
    end

    @testset "closed form inner: interpolation accuracy" begin
        method = ChebyshevProxyMethod(BlsTestMethod(), box; tol = 1e-9, maxdegree = 64)
        proxy = fit(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.report)
        @info "closed form inner, tol = 1e-9" rep
        @test all(s -> s in (:tol, :plateau), rep.status)
        @test rep.calls == rep.degrees[1] + 1 + method.nvalidation  # one smile call per σ node, + validation
        @test rep.price_error < 1e-7
        @test rep.vol_error < 1e-6
        for σ in (0.1, 0.17, 0.3, 0.5)
            @test pricer(BlackScholesProcess(σ), und, rf, proxy, smile) ≈ blsprice.(S0, smile.K, r, T, σ, d, smile.isCall) atol = 1e-7
        end
        # a looser tol stops at a lower degree
        coarse = fit(ChebyshevProxyMethod(BlsTestMethod(), box; tol = 1e-3), BlackScholesProcess(0.2), und, rf; T = T)
        @test all(only(coarse.report).degrees .<= rep.degrees)
        @test only(coarse.report).price_error < 1e-2
    end

    @testset "BS by Monte Carlo with many paths vs the closed form" begin
        mc = MonteCarloConfiguration(400_000, 1; sampling = FinancialMonteCarlo.AntitheticMC(), seed = 7)
        method = ChebyshevProxyMethod(mc, (σ = (0.15, 0.35), logmoneyness = (-0.3, 0.2)); maxdegree = 16)
        proxy = fit(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.report)
        @info "Monte Carlo inner, 4e5 antithetic paths, default tol" rep
        Kin = F .* exp.(range(-0.25, 0.15; length = 7))
        sm = EuropeanOptionSmile(T, collect(Kin), fill(true, length(Kin)))
        for σ in (0.18, 0.27)
            model = BlackScholesProcess(σ)
            se = sqrt.(FinancialMonteCarlo.variance(model, und, rf, mc, sm) ./ mc.Nsim)
            # known accuracy: the Monte Carlo error (a few standard errors) plus the interpolation error
            @test all(abs.(pricer(model, und, rf, proxy, sm) .- blsprice.(S0, sm.K, r, T, σ, d, true)) .<= 5 .* se .+ 2 * rep.price_error)
        end
    end

    @testset "seeded Monte Carlo" begin
        mc = MonteCarloConfiguration(20_000, 1; seed = 3)
        method = ChebyshevProxyMethod(mc, box; tol = 1e-6, maxdegree = 32)
        proxy = fit(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.report)
        @info "seeded Monte Carlo, tol below the noise floor" rep
        # tol is below the noise floor: the degrees stop on a plateau or at maxdegree, and the floor is reported
        @test !any(==(:tol), rep.status)
        @test rep.floor > 1e-6
        # deterministic: the same fit twice gives the same interpolant
        proxy2 = @test_logs (:warn, r"maxdegree") match_mode = :any fit(method, BlackScholesProcess(0.2), und, rf; T = T)
        @test proxy2.slices[1].call.coefs == proxy.slices[1].call.coefs
        @test proxy2.slices[1].put.coefs == proxy.slices[1].put.coefs
        # the proxy reproduces the same-seed Monte Carlo pricer off the nodes
        for σ in (0.13, 0.29, 0.44)
            model = BlackScholesProcess(σ)
            @test pricer(model, und, rf, proxy, smile) ≈ pricer(model, und, rf, mc, smile) atol = 5 * rep.price_error + 1e-3
        end
        # the default tol is the Monte Carlo standard error
        auto = fit(ChebyshevProxyMethod(mc, box), BlackScholesProcess(0.2), und, rf; T = T)
        @test 1e-3 < only(auto.report).tol < 1
        # two parameters: Variance Gamma over (σ, θ)
        vg = VarianceGammaProcess(0.2, -0.1, 0.2)
        vgmethod = ChebyshevProxyMethod(MonteCarloConfiguration(10_000, 1; seed = 1), (σ = (0.15, 0.3), θ = (-0.2, 0.0), logmoneyness = (-0.3, 0.2)); maxdegree = (8, 8, 16))
        vgproxy = fit(vgmethod, vg, und, rf; params = (:σ, :θ), T = [0.5, T])
        @test length(vgproxy.report) == 2
        @test all(rep -> rep.calls <= 9 * 9 + vgmethod.nvalidation + 1, vgproxy.report)
        K2 = F .* exp.(range(-0.25, 0.15; length = 5))
        sm2 = EuropeanOptionSmile(0.5, collect(K2), [true, false, true, false, true])
        m2 = VarianceGammaProcess(0.22, -0.13, 0.2)
        @test pricer(m2, und, rf, vgproxy, sm2) ≈ [pricer(m2, und, rf, vgproxy, EuropeanOption(0.5, K, c)) for (K, c) in zip(sm2.K, sm2.isCall)] rtol = 1e-12
        @test pricer(m2, und, rf, vgproxy, sm2) ≈ pricer(m2, und, rf, vgmethod.inner, sm2) atol = 0.05
        # κ is not a dimension of the proxy
        @test_throws ArgumentError pricer(VarianceGammaProcess(0.22, -0.13, 0.25), und, rf, vgproxy, sm2)
        # a surface of the fitted maturities, through FinancialMonteCarlo's loop over the smiles
        surface = FinancialMonteCarlo.EuropeanOptionSurface([0.5, T], [collect(K2), collect(K2)], [fill(true, 5), fill(false, 5)])
        @test pricer(m2, und, rf, vgproxy, surface) ≈ vcat(pricer(m2, und, rf, vgproxy, EuropeanOptionSmile(0.5, collect(K2), fill(true, 5))), pricer(m2, und, rf, vgproxy, EuropeanOptionSmile(T, collect(K2), fill(false, 5))))
    end

    @testset "refusal of an unseeded Monte Carlo" begin
        unseeded = MonteCarloConfiguration(1_000, 1; reseed = false)
        err = try
            fit(ChebyshevProxyMethod(unseeded, box), BlackScholesProcess(0.2), und, rf; T = T)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("reseed", err.msg)
    end

    proxy = fit(ChebyshevProxyMethod(BlsTestMethod(), box; tol = 1e-9, maxdegree = 64), BlackScholesProcess(0.2), und, rf; T = T)

    @testset "DomainError outside the box, ArgumentError on other inputs" begin
        @test_throws DomainError pricer(BlackScholesProcess(0.6), und, rf, proxy, EuropeanOption(T, 100.0))
        @test_throws DomainError pricer(BlackScholesProcess(0.05), und, rf, proxy, smile)
        @test_throws DomainError pricer(BlackScholesProcess(0.2), und, rf, proxy, EuropeanOption(T, 200.0))
        @test_throws DomainError pricer(BlackScholesProcess(0.2), und, rf, proxy, EuropeanOptionSmile(T, [100.0, 50.0], [true, true]))
        @test_throws ArgumentError pricer(BlackScholesProcess(0.2), und, rf, proxy, EuropeanOption(2.0, 100.0))
        @test_throws ArgumentError pricer(BlackScholesProcess(0.2), Underlying(101.0, d), rf, proxy, EuropeanOption(T, 100.0))
        @test_throws ArgumentError pricer(BlackScholesProcess(0.2), und, ZeroRate(0.03), proxy, EuropeanOption(T, 100.0))
        @test_throws ArgumentError pricer(VarianceGammaProcess(0.2, -0.1, 0.2), und, rf, proxy, EuropeanOption(T, 100.0))
    end

    @testset "smile vs points, calls and puts" begin
        for σ in (0.12, 0.25, 0.41)
            model = BlackScholesProcess(σ)
            points = [pricer(model, und, rf, proxy, EuropeanOption(T, K, c)) for (K, c) in zip(smile.K, smile.isCall)]
            @test pricer(model, und, rf, proxy, smile) ≈ points rtol = 1e-12 atol = 1e-12
            @test points ≈ blsprice.(S0, smile.K, r, T, σ, d, smile.isCall) atol = 1e-7
        end
    end

    @testset "gradients: ForwardDiff and Zygote vs finite differences" begin
        model0 = BlackScholesProcess(0.2)
        target = blsprice.(S0, smile.K, r, T, 0.23, d, smile.isCall)
        loss_smile(x) = sum(abs2, pricer(set_parameters!(model0, x), und, rf, proxy, smile) .- target)
        loss_points(x) = sum(abs2, [pricer(set_parameters!(model0, x), und, rf, proxy, EuropeanOption(T, K, c)) for (K, c) in zip(smile.K, smile.isCall)] .- target)
        for loss in (loss_smile, loss_points), x in ([0.3], [0.17])
            g = fd(loss, x)
            @test ForwardDiff.gradient(loss, x) ≈ g rtol = 1e-6
            @test Zygote.gradient(loss, x)[1] ≈ g rtol = 1e-6
        end
        # the rule of the smile kernel in two parameter dimensions and in the log-moneyness
        mc = MonteCarloConfiguration(5_000, 1; seed = 2)
        vgproxy = fit(ChebyshevProxyMethod(mc, (σ = (0.15, 0.3), θ = (-0.2, 0.0), logmoneyness = (-0.3, 0.2)); maxdegree = 8), VarianceGammaProcess(0.2, -0.1, 0.2), und, rf; params = (:σ, :θ), T = T)
        sm = EuropeanOptionSmile(T, F .* exp.([-0.2, -0.05, 0.1]), [true, false, true])
        vgloss(x) = sum(abs2, pricer(set_parameters!(VarianceGammaProcess(0.2, -0.1, 0.2), [x[1], x[2], 0.2]), und, rf, vgproxy, sm))
        x = [0.21, -0.07]
        g = fd(vgloss, x)
        @test ForwardDiff.gradient(vgloss, x) ≈ g rtol = 1e-6
        @test Zygote.gradient(vgloss, x)[1] ≈ g rtol = 1e-6
        slice = vgproxy.slices[1]
        xθ, xk = (0.3, -0.4), [-0.9, 0.1, 0.75]
        f(xs) = sum(abs2, FinancialChebyshev.smile_values(slice, (xs[1], xs[2]), xs[3:end], [true, false, true]))
        @test Zygote.gradient(f, vcat(collect(xθ), xk))[1] ≈ fd(f, vcat(collect(xθ), xk)) rtol = 1e-7
    end

    @testset "Float32" begin
        box32 = (σ = (0.1f0, 0.5f0), logmoneyness = (-0.5f0, 0.3f0))
        und32, rf32 = Underlying(100.0f0, 0.01f0), ZeroRate(0.02f0)
        proxy32 = fit(ChebyshevProxyMethod(BlsTestMethod(), box32; maxdegree = 32), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        sm32 = EuropeanOptionSmile(1.0f0, Float32.(smile.K), smile.isCall)
        p32 = pricer(BlackScholesProcess(0.25f0), und32, rf32, proxy32, sm32)
        @test eltype(p32) == Float32
        @test p32 ≈ blsprice.(S0, smile.K, r, T, 0.25, d, smile.isCall) atol = 1e-2
        @test pricer(BlackScholesProcess(0.25f0), und32, rf32, proxy32, EuropeanOption(1.0f0, 100.0f0)) isa Float32
        g32 = ForwardDiff.gradient(x -> sum(pricer(set_parameters!(BlackScholesProcess(0.2f0), x), und32, rf32, proxy32, sm32)), [0.25f0])
        @test eltype(g32) == Float32
        @test Zygote.gradient(x -> sum(pricer(set_parameters!(BlackScholesProcess(0.2f0), x), und32, rf32, proxy32, sm32)), [0.25f0])[1] ≈ g32 rtol = 1e-4
        # a Float32 Monte Carlo inner method
        mcproxy32 = fit(ChebyshevProxyMethod(MonteCarloConfiguration(10_000, 1), box32; maxdegree = 16), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        @test eltype(pricer(BlackScholesProcess(0.25f0), und32, rf32, mcproxy32, sm32)) == Float32
    end
end
