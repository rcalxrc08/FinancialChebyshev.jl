using FinancialChebyshev, FinancialMonteCarlo, FinancialClosedForms, FinancialFFT, Test
using ForwardDiff, Zygote, FiniteDifferences
using FinancialMonteCarlo: EuropeanOptionSmile, set_parameters!

# The closed form: FinancialClosedForms' AnalyticMethod, the fast inner method (it isolates the interpolation error) and
# the Black-Scholes reference.
closed_form(σ, und, rf, payoff) = pricer(BlackScholesProcess(σ), und, rf, AnalyticMethod(), payoff)

const S0, r, d, T = 100.0, 0.02, 0.01, 1.0
const und, rf = Underlying(S0, d), ZeroRate(r)
const F = S0 * exp((r - d) * T)
const box = (σ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))
const Ks = F .* exp.(range(-0.45, 0.25; length = 12))
const flags = [isodd(i) for i in eachindex(Ks)]
const smile = EuropeanOptionSmile(T, collect(Ks), flags)

fd(f, x) = FiniteDifferences.grad(central_fdm(5, 1), f, x)[1]

# A smile between the log-moneyness nodes of the box (-0.4, 0.25), calls and puts
const Kin = F .* exp.(range(-0.35, 0.2; length = 9))
const smin = EuropeanOptionSmile(T, collect(Kin), [isodd(i) for i in eachindex(Kin)])

# Fit `params` of `model` with `inner` over `box`, then compare the proxy with `reference` at the parameter points `θs`
function check_model(inner, model, params, box, θs, reference; atol, kw...)
    proxy = fit(ChebyshevProxyMethod(inner, box; kw...), model, und, rf; params = params, T = T)
    rep = only(proxy.report)
    for θ in θs
        m = set_parameters!(model, θ)
        @test pricer(m, und, rf, proxy, smin) ≈ pricer(m, und, rf, reference, smin) atol = atol
    end
    return proxy, rep
end

@testset "FinancialChebyshev" begin
    @testset "settings" begin
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (σ = (0.1, 0.5),))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (σ = (0.5, 0.1), logmoneyness = (-0.5, 0.3)))
        @test_throws DomainError ChebyshevProxyMethod(AnalyticMethod(), box; tol = -1.0)
        @test_throws DomainError ChebyshevProxyMethod(AnalyticMethod(), box; plateau = 1)
        method = ChebyshevProxyMethod(AnalyticMethod(), box)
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
        method = ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-9, maxdegree = 64)
        proxy = fit(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.report)
        @info "closed form inner, tol = 1e-9" rep
        @test all(s -> s in (:tol, :plateau), rep.status)
        @test rep.calls == rep.degrees[1] + 1 + method.nvalidation  # one smile call per σ node, + validation
        @test rep.price_error < 1e-7
        @test rep.vol_error < 1e-6
        for σ in (0.1, 0.17, 0.3, 0.5)
            @test pricer(BlackScholesProcess(σ), und, rf, proxy, smile) ≈ closed_form(σ, und, rf, smile) atol = 1e-7
        end
        # a looser tol stops at a lower degree
        coarse = fit(ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-3), BlackScholesProcess(0.2), und, rf; T = T)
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
            @test all(abs.(pricer(model, und, rf, proxy, sm) .- closed_form(σ, und, rf, sm)) .<= 5 .* se .+ 2 * rep.price_error)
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

    @testset "tuple elements and the shift as dimensions (#7)" begin
        box_lm = (logmoneyness = (-0.4, 0.25),)
        # the second volatility and the first weight of a lognormal mixture, against FinancialClosedForms
        lnm = LogNormalMixture((0.15, 0.3), (0.6,))
        mixbox = (η = (nothing, (0.2, 0.4)), λ = ((0.4, 0.8),), box_lm...)
        proxy, rep = check_model(AnalyticMethod(), lnm, ((:η, 2), (:λ, 1)), mixbox, [(η = (0.15, 0.23), λ = (0.47,)), (η = (0.15, 0.37), λ = (0.71,))], AnalyticMethod(); atol = 1e-6, tol = 1e-8, maxdegree = 64)
        @info "LogNormalMixture over (η[2], λ[1])" rep
        @test rep.price_error < 1e-6
        @test FinancialChebyshev.fitted_parameters(proxy) == ((:η, 2), (:λ, 1))
        # the element of η that is not a dimension must stay at its fitted value; the other is checked against the box
        @test_throws ArgumentError pricer(LogNormalMixture((0.16, 0.3), (0.6,)), und, rf, proxy, smin)
        @test_throws DomainError pricer(LogNormalMixture((0.15, 0.45), (0.6,)), und, rf, proxy, smin)
        @test pricer(LogNormalMixture((0.15, 0.3), (0.6,)), und, rf, proxy, smin) isa Vector{Float64}
        # the shift of a displaced diffusion, with its volatility
        shifted = ShiftedProcess(BlackScholesProcess(0.2), 0.1)
        sproxy, srep = check_model(AnalyticMethod(), shifted, (:σ, :α), (σ = (0.15, 0.3), α = (0.0, 0.3), box_lm...), [(σ = 0.17, α = 0.05), (σ = 0.27, α = 0.22)], AnalyticMethod(); atol = 1e-6, tol = 1e-8, maxdegree = 64)
        @info "ShiftedProcess(BlackScholesProcess) over (σ, α)" srep
        # another inner model, with the same parameter names, is another model
        @test_throws ArgumentError pricer(ShiftedProcess(BachelierProcess(0.2), 0.1), und, rf, sproxy, smin)
        @test_throws DomainError pricer(ShiftedProcess(BlackScholesProcess(0.2), 0.35), und, rf, sproxy, smin)
        sloss(x) = sum(abs2, pricer(set_parameters!(shifted, x), und, rf, sproxy, smin))
        for x in ([0.21, 0.13], [0.26, 0.04])
            g = fd(sloss, x)
            @test ForwardDiff.gradient(sloss, x) ≈ g rtol = 1e-6
            @test Zygote.gradient(sloss, x)[1] ≈ g rtol = 1e-6
        end
        # a tuple element and the shift together: the shifted mixture
        smix = ShiftedProcess(lnm, 0.1)
        check_model(AnalyticMethod(), smix, ((:η, 2), :α), (η = (nothing, (0.2, 0.4)), α = (0.0, 0.3), box_lm...), [(η = (0.15, 0.27), λ = (0.6,), α = 0.17)], AnalyticMethod(); atol = 1e-6, tol = 1e-8, maxdegree = 64)
        # Float32
        lnm32 = LogNormalMixture((0.15f0, 0.3f0), (0.6f0,))
        und32, rf32 = Underlying(100.0f0, 0.01f0), ZeroRate(0.02f0)
        p32 = fit(ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2f0, 0.4f0)), logmoneyness = (-0.4f0, 0.25f0)); maxdegree = 32), lnm32, und32, rf32; params = ((:η, 2),), T = 1.0f0)
        @test eltype(pricer(LogNormalMixture((0.15f0, 0.33f0), (0.6f0,)), und32, rf32, p32, EuropeanOptionSmile(1.0f0, Float32.(smin.K), smin.isCall))) == Float32
        # the errors of the API
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, nothing), box_lm...))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.4, 0.2)), box_lm...))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (logmoneyness = ((-0.4, 0.25),),))
        method = ChebyshevProxyMethod(AnalyticMethod(), mixbox)
        @test_throws ArgumentError fit(method, lnm, und, rf; params = (:η,), T = T)          # a tuple: name an element
        @test_throws ArgumentError fit(method, lnm, und, rf; params = (:η, 2), T = T)        # two names, 2 is not one
        @test_throws ArgumentError fit(method, lnm, und, rf; params = ((:η, 3),), T = T)     # no third element
        @test_throws ArgumentError fit(method, lnm, und, rf; params = ((:η, 1),), T = T)     # no bounds for η[1]
        @test_throws ArgumentError fit(method, BlackScholesProcess(0.2), und, rf; params = ((:σ, 1),), T = T)
        @test_throws ArgumentError fit(ChebyshevProxyMethod(AnalyticMethod(), (η = ((0.2, 0.4),), box_lm...)), lnm, und, rf; params = ((:η, 1),), T = T)
    end

    @testset "other models: Heston, Merton, Kou, NIG (FinancialFFT), Bachelier (seeded Monte Carlo)" begin
        box_lm = (logmoneyness = (-0.4, 0.25),)
        cos = CosMethod(512)
        # FinancialFFT is both the inner method and the reference: the proxy error alone, off the nodes
        for (model, params, box, θs) in ((HestonProcess(0.3, 0.2, 0.0, 1.5, -0.6, 0.04), (:σ₀, :ρ), (σ₀ = (0.15, 0.3), ρ = (-0.8, -0.3)), [(σ₀ = 0.17, ρ = -0.71), (σ₀ = 0.26, ρ = -0.37)]), (MertonProcess(0.2, 1.0, -0.05, 0.1), (:σ, :λ), (σ = (0.1, 0.3), λ = (0.5, 2.0)), [(σ = 0.13, λ = 0.7), (σ = 0.27, λ = 1.8)]), (KouProcess(0.2, 1.0, 0.4, 10.0, 15.0), (:σ, :p), (σ = (0.1, 0.3), p = (0.2, 0.6)), [(σ = 0.14, p = 0.25), (σ = 0.28, p = 0.55)]), (NormalInverseGaussianProcess(0.2, -0.1, 0.2), (:θ, :κ), (θ = (-0.2, 0.0), κ = (0.1, 0.4)), [(θ = -0.17, κ = 0.13), (θ = -0.03, κ = 0.37)]))
            proxy, rep = check_model(cos, model, params, merge(box, box_lm), θs, cos; atol = 1e-5, maxdegree = 32)
            @info "$(nameof(typeof(model))) over $params, CosMethod inner" rep
            @test all(s -> s in (:tol, :plateau), rep.status)
            @test rep.price_error < 1e-5
        end
        # Bachelier (no Fourier or closed form pricer in the ecosystem): the proxy reproduces the same-seed Monte Carlo
        mc = MonteCarloConfiguration(20_000, 1; seed = 5)
        proxy, rep = check_model(mc, BachelierProcess(20.0), (:σ,), (σ = (15.0, 25.0), box_lm...), [(σ = 16.3,), (σ = 23.9,)], mc; atol = 0.05, maxdegree = 16)
        @info "Bachelier over σ, seeded Monte Carlo inner" rep
        @test rep.price_error < rep.tol  # below the Monte Carlo standard error, the default tol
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

    proxy = fit(ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-9, maxdegree = 64), BlackScholesProcess(0.2), und, rf; T = T)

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
            @test points ≈ closed_form(σ, und, rf, smile) atol = 1e-7
        end
    end

    @testset "gradients: ForwardDiff and Zygote vs finite differences" begin
        model0 = BlackScholesProcess(0.2)
        target = closed_form(0.23, und, rf, smile)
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
        proxy32 = fit(ChebyshevProxyMethod(AnalyticMethod(), box32; maxdegree = 32), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        sm32 = EuropeanOptionSmile(1.0f0, Float32.(smile.K), smile.isCall)
        p32 = pricer(BlackScholesProcess(0.25f0), und32, rf32, proxy32, sm32)
        @test eltype(p32) == Float32
        @test p32 ≈ closed_form(0.25, und, rf, smile) atol = 1e-2
        @test pricer(BlackScholesProcess(0.25f0), und32, rf32, proxy32, EuropeanOption(1.0f0, 100.0f0)) isa Float32
        g32 = ForwardDiff.gradient(x -> sum(pricer(set_parameters!(BlackScholesProcess(0.2f0), x), und32, rf32, proxy32, sm32)), [0.25f0])
        @test eltype(g32) == Float32
        @test Zygote.gradient(x -> sum(pricer(set_parameters!(BlackScholesProcess(0.2f0), x), und32, rf32, proxy32, sm32)), [0.25f0])[1] ≈ g32 rtol = 1e-4
        # a Float32 Monte Carlo inner method
        mcproxy32 = fit(ChebyshevProxyMethod(MonteCarloConfiguration(10_000, 1), box32; maxdegree = 16), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        @test eltype(pricer(BlackScholesProcess(0.25f0), und32, rf32, mcproxy32, sm32)) == Float32
    end
end
