using FinancialChebyshev, FinancialMonteCarlo, FinancialClosedForms, FinancialFFT, Test
using ForwardDiff, Zygote, FiniteDifferences
using ADTypes: AutoEnzyme, AutoMooncake, AutoMooncakeForward
import DifferentiationInterface as DI
import Enzyme, Mooncake
using FinancialMonteCarlo: EuropeanOptionSmile, with_parameters

# The closed form: FinancialClosedForms' AnalyticMethod, the fast inner method (it isolates the interpolation error) and
# the Black-Scholes reference.
slice_of(plan, T) = FinancialChebyshev.fitted_slice(plan.structure, plan.method, T)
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

# The prices of the plan at another model
price(plan, model, payoff) = solve(with_model(plan, model), payoff)

# Fit `params` of `model` with `inner` over `box`, then compare the proxy with `reference` at the parameter points `θs`
function check_model(inner, model, params, box, θs, reference; atol, kw...)
    method = ChebyshevProxyMethod(inner, box; kw...)
    @test FinancialChebyshev.proxy_dimensions(method) == params
    plan = init(method, model, und, rf; T = T)
    rep = only(plan.structure.reports)
    for θ in θs
        m = with_parameters(model, θ)
        @test price(plan, m, smin) ≈ pricer(m, und, rf, reference, smin) atol = atol
    end
    return plan, rep
end

@testset "FinancialChebyshev" begin
    @testset "settings" begin
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (σ = (0.1, 0.5),))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (σ = (0.5, 0.1), logmoneyness = (-0.5, 0.3)))
        @test_throws DomainError ChebyshevProxyMethod(AnalyticMethod(), box; tol = -1.0)
        @test_throws DomainError ChebyshevProxyMethod(AnalyticMethod(), box; plateau = 1)
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), box; params = (:κ,))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), box; params = (:logmoneyness,))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), box; params = (:σ, :σ))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (logmoneyness = (-0.5, 0.3),))
        method = ChebyshevProxyMethod(AnalyticMethod(), box)
        @test_throws ArgumentError ChebyshevProxyMethod(method, box)
        @test_throws ArgumentError init(ChebyshevProxyMethod(AnalyticMethod(), (κ = (0.1, 0.5), logmoneyness = (-0.5, 0.3))), BlackScholesProcess(0.2), und, rf; T = T)
        @test_throws ArgumentError init(method, BlackScholesProcess(0.2), und, rf; T = [T, T])
        @test_throws DomainError init(method, BlackScholesProcess(0.2), und, rf; T = -T)
        @test_throws ArgumentError init(ChebyshevProxyMethod(AnalyticMethod(), box; mindegree = (8, 8, 8)), BlackScholesProcess(0.2), und, rf; T = T)
        # the method prices through a plan
        @test_throws ArgumentError pricer(BlackScholesProcess(0.2), und, rf, method, EuropeanOption(T, 100.0))
        @test_throws ArgumentError solve(init(method, BlackScholesProcess(0.2), und, rf), BinaryEuropeanOption(T, 100.0))
        # the fit is not part of a derivative
        @test_throws ArgumentError ForwardDiff.derivative(σ -> solve(init(method, BlackScholesProcess(σ), und, rf), EuropeanOption(T, 100.0)), 0.2)
    end

    @testset "init: the maturities given there, the others at their first payoff" begin
        method = ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-9, maxdegree = 64)
        model = BlackScholesProcess(0.25)
        plan = @inferred init(method, BlackScholesProcess(0.2), und, rf)
        fitted(plan) = [report.T for report in plan.structure.reports]
        @test isempty(fitted(plan))
        half = EuropeanOptionSmile(0.5, smile.K, smile.isCall)
        surface = FinancialMonteCarlo.EuropeanOptionSurface([0.5, T], [smile.K, smile.K], [flags, flags])
        @test (@inferred price(plan, model, smile)) ≈ closed_form(0.25, und, rf, smile) atol = 1e-7
        @test fitted(plan) == [T]
        # a surface: its smiles one after the other, the fitted maturity kept
        slice = slice_of(plan, T)
        @test (@inferred price(plan, model, surface)) ≈ [closed_form(0.25, und, rf, half); closed_form(0.25, und, rf, smile)] atol = 1e-7
        @test fitted(plan) == [T, 0.5]
        @test slice_of(plan, T) === slice
        # the same interpolants as when init fits them, and the prices of an array of options
        eager = init(method, BlackScholesProcess(0.2), und, rf; T = [0.5, T])
        @test fitted(eager) == [0.5, T]
        @test price(eager, model, surface) == price(plan, model, surface)
        @test solve.(with_model(eager, model), [EuropeanOption(t, 95.0) for t in (0.5, T)]) == [price(plan, model, EuropeanOption(t, 95.0)) for t in (0.5, T)]
        # widen! fits a maturity and has no size to change
        third = init(method, BlackScholesProcess(0.2), und, rf)
        @test !FinancialMonteCarlo.widen!(third, smile)
        @test fitted(third) == [T]
        # and throws where the box does not hold the payoffs, so that a calibration stops before it starts
        @test_throws DomainError FinancialMonteCarlo.widen!(third, EuropeanOption(T, 200.0))
        @test_throws ArgumentError FinancialMonteCarlo.widen!(with_model(third, VarianceGammaProcess(0.2, -0.1, 0.2)), smile)
        @test occursin("maturities [1.0]", sprint(show, third.structure))
        # several threads on one plan: one fit
        shared = init(method, BlackScholesProcess(0.2), und, rf)
        tasks = [Threads.@spawn(price(shared, model, smile)) for _ = 1:4]
        @test allequal(fetch.(tasks))
        @test fitted(shared) == [T]
    end

    @testset "another market: one fit (scales_with_forward)" begin
        method(inner) = ChebyshevProxyMethod(inner, box; tol = 1e-9, maxdegree = 64)
        und2, rf2 = Underlying(130.0, 0.03), ZeroRate(-0.01)
        sm2 = EuropeanOptionSmile(T, (1.3 * exp(-0.05)) .* smile.K, flags)
        plan = init(method(AnalyticMethod()), BlackScholesProcess(0.2), und, rf; T = T)
        moved = with_market(with_model(plan, BlackScholesProcess(0.25)), und2, rf2)
        @test solve(moved, sm2) ≈ closed_form(0.25, und2, rf2, sm2) atol = 1e-7
        @test solve(moved, EuropeanOption(T, 120.0, false)) ≈ closed_form(0.25, und2, rf2, EuropeanOption(T, 120.0, false)) atol = 1e-7
        @test length(plan.structure.reports) == 1
        # curves, whose integrals to T are what a European price depends on
        curve = ZeroRate(FinancialMonteCarlo.RateCurve([0.0, 0.01, 0.02], T))
        @test solve(with_market(plan, und, curve), smile) ≈ closed_form(0.2, und, curve, smile) atol = 1e-7
        # every model that claims the scaling, against its own inner method on the other market, the same random numbers in both
        mc = MonteCarloConfiguration(2_000, 3; seed = 4)
        for model in (BlackScholesProcess(0.2), HestonProcess(0.3, 0.2, 0.0, 1.5, -0.6, 0.04), MertonProcess(0.2, 1.0, -0.05, 0.1), KouProcess(0.2, 1.0, 0.4, 10.0, 15.0), VarianceGammaProcess(0.2, -0.1, 0.2), NormalInverseGaussianProcess(0.2, -0.1, 0.2), LogNormalMixture((0.15, 0.3), (0.6,)), ShiftedProcess(BlackScholesProcess(0.2), 0.1), ShiftedProcess(LogNormalMixture((0.15, 0.3), (0.6,)), 0.1))
            @test FinancialChebyshev.scales_with_forward(model)
            forward(u, z) = u.S0 * exp(z.r * T - u.d * T)
            scaled = EuropeanOptionSmile(T, smile.K .* (forward(und2, rf2) / forward(und, rf)), flags)
            carried(u) = u.S0 * exp(-u.d * T)
            @test pricer(model, und2, rf2, mc, scaled) ≈ pricer(model, und, rf, mc, smile) .* (carried(und2) / carried(und)) rtol = 1e-10
        end
        # the volatility of Bachelier is in units of the price
        bachelier = BachelierProcess(20.0)
        @test !FinancialChebyshev.scales_with_forward(bachelier)
        @test !FinancialChebyshev.scales_with_forward(ShiftedProcess(bachelier, 0.1))
        bplan = init(ChebyshevProxyMethod(MonteCarloConfiguration(1_000, 1), (σ = (15.0, 25.0), logmoneyness = (-0.4, 0.25)); mindegree = 4, maxdegree = 4), bachelier, und, rf)
        @test_throws ArgumentError solve(with_market(bplan, und2, rf), smin)
        @test_throws ArgumentError solve(with_market(bplan, und, rf2), smin)
        @test isempty(bplan.structure.reports)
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
        proxy = init(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.structure.reports)
        @info "closed form inner, tol = 1e-9" rep
        @test all(s -> s in (:tol, :plateau), rep.status)
        @test rep.calls == rep.degrees[1] + 1 + method.nvalidation  # one smile call per σ node, + validation
        @test rep.price_error < 1e-7
        @test rep.vol_error < 1e-6
        for σ in (0.1, 0.17, 0.3, 0.5)
            @test price(proxy, BlackScholesProcess(σ), smile) ≈ closed_form(σ, und, rf, smile) atol = 1e-7
        end
        # a looser tol stops at a lower degree
        coarse = init(ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-3), BlackScholesProcess(0.2), und, rf; T = T)
        @test all(only(coarse.structure.reports).degrees .<= rep.degrees)
        @test only(coarse.structure.reports).price_error < 1e-2
    end

    @testset "BS by Monte Carlo with many paths vs the closed form" begin
        mc = MonteCarloConfiguration(400_000, 1; sampling = FinancialMonteCarlo.AntitheticMC(), seed = 7)
        method = ChebyshevProxyMethod(mc, (σ = (0.15, 0.35), logmoneyness = (-0.3, 0.2)); maxdegree = 16)
        proxy = init(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.structure.reports)
        @info "Monte Carlo inner, 4e5 antithetic paths, default tol" rep
        Kin = F .* exp.(range(-0.25, 0.15; length = 7))
        sm = EuropeanOptionSmile(T, collect(Kin), fill(true, length(Kin)))
        for σ in (0.18, 0.27)
            model = BlackScholesProcess(σ)
            se = sqrt.(FinancialMonteCarlo.variance(model, und, rf, mc, sm) ./ mc.Nsim)
            # known accuracy: the Monte Carlo error (a few standard errors) plus the interpolation error
            @test all(abs.(price(proxy, model, sm) .- closed_form(σ, und, rf, sm)) .<= 5 .* se .+ 2 * rep.price_error)
        end
    end

    @testset "seeded Monte Carlo" begin
        mc = MonteCarloConfiguration(20_000, 1; seed = 3)
        method = ChebyshevProxyMethod(mc, box; tol = 1e-6, maxdegree = 32)
        proxy = init(method, BlackScholesProcess(0.2), und, rf; T = T)
        rep = only(proxy.structure.reports)
        @info "seeded Monte Carlo, tol below the noise floor" rep
        # tol is below the noise floor: the degrees stop on a plateau or at maxdegree, and the floor is reported
        @test !any(==(:tol), rep.status)
        @test rep.floor > 1e-6
        # deterministic: the same fit twice gives the same interpolant
        proxy2 = @test_logs (:warn, r"maxdegree") match_mode = :any init(method, BlackScholesProcess(0.2), und, rf; T = T)
        @test slice_of(proxy2, T).call.coefs == slice_of(proxy, T).call.coefs
        @test slice_of(proxy2, T).put.coefs == slice_of(proxy, T).put.coefs
        # the proxy reproduces the same-seed Monte Carlo pricer off the nodes
        for σ in (0.13, 0.29, 0.44)
            model = BlackScholesProcess(σ)
            @test price(proxy, model, smile) ≈ pricer(model, und, rf, mc, smile) atol = 5 * rep.price_error + 1e-3
        end
        # the default tol is the Monte Carlo standard error
        auto = init(ChebyshevProxyMethod(mc, box), BlackScholesProcess(0.2), und, rf; T = T)
        @test 1e-3 < only(auto.structure.reports).tol < 1
        # two parameters: Variance Gamma over (σ, θ)
        vg = VarianceGammaProcess(0.2, -0.1, 0.2)
        vgmethod = ChebyshevProxyMethod(MonteCarloConfiguration(10_000, 1; seed = 1), (σ = (0.15, 0.3), θ = (-0.2, 0.0), logmoneyness = (-0.3, 0.2)); maxdegree = (8, 8, 16))
        vgproxy = init(vgmethod, vg, und, rf; T = [0.5, T])
        @test length(vgproxy.structure.reports) == 2
        @test all(rep -> rep.calls <= 9 * 9 + vgmethod.nvalidation + 1, vgproxy.structure.reports)
        K2 = F .* exp.(range(-0.25, 0.15; length = 5))
        sm2 = EuropeanOptionSmile(0.5, collect(K2), [true, false, true, false, true])
        m2 = VarianceGammaProcess(0.22, -0.13, 0.2)
        @test price(vgproxy, m2, sm2) ≈ [price(vgproxy, m2, EuropeanOption(0.5, K, c)) for (K, c) in zip(sm2.K, sm2.isCall)] rtol = 1e-12
        @test price(vgproxy, m2, sm2) ≈ pricer(m2, und, rf, vgmethod.inner, sm2) atol = 0.05
        # κ is not a dimension of the proxy
        @test_throws ArgumentError price(vgproxy, VarianceGammaProcess(0.22, -0.13, 0.25), sm2)
        # a surface of the fitted maturities, through FinancialMonteCarlo's loop over the smiles
        surface = FinancialMonteCarlo.EuropeanOptionSurface([0.5, T], [collect(K2), collect(K2)], [fill(true, 5), fill(false, 5)])
        @test price(vgproxy, m2, surface) ≈ vcat(price(vgproxy, m2, EuropeanOptionSmile(0.5, collect(K2), fill(true, 5))), price(vgproxy, m2, EuropeanOptionSmile(T, collect(K2), fill(false, 5))))
    end

    @testset "tuple elements and the shift as dimensions (#7)" begin
        box_lm = (logmoneyness = (-0.4, 0.25),)
        # the second volatility and the first weight of a lognormal mixture, against FinancialClosedForms
        lnm = LogNormalMixture((0.15, 0.3), (0.6,))
        mixbox = (η = (nothing, (0.2, 0.4)), λ = ((0.4, 0.8),), box_lm...)
        proxy, rep = check_model(AnalyticMethod(), lnm, ((:η, 2), (:λ, 1)), mixbox, [(η = (0.15, 0.23), λ = (0.47,)), (η = (0.15, 0.37), λ = (0.71,))], AnalyticMethod(); atol = 1e-6, tol = 1e-8, maxdegree = 64)
        @info "LogNormalMixture over (η[2], λ[1])" rep
        @test rep.price_error < 1e-6
        # the element of η that is not a dimension must stay at its fitted value; the other is checked against the box
        @test_throws ArgumentError price(proxy, LogNormalMixture((0.16, 0.3), (0.6,)), smin)
        @test_throws DomainError price(proxy, LogNormalMixture((0.15, 0.45), (0.6,)), smin)
        # the reverse rule that reads the dimensions, tuple elements too, and that of a flat market; curves are traced
        flat(x) = Underlying(x[3], x[4]), ZeroRate(x[5])
        curves(x) = Underlying(x[3], FinancialMonteCarlo.RateCurve([x[4], 0.02], [0.5, 2.0])), ZeroRate(FinancialMonteCarlo.RateCurve([x[5], 0.03], [0.5, 2.0]))
        for market in (flat, curves), payoff in (smin, EuropeanOption(T, 95.0, false))
            f(x) = sum(solve(with_market(with_model(proxy, LogNormalMixture((0.15, x[1]), (x[2],))), market(x)...), payoff))
            x = [0.27, 0.55, 104.0, 0.015, 0.03]
            @test Zygote.gradient(f, x)[1] ≈ ForwardDiff.gradient(f, x) rtol = 1e-12
        end
        @test price(proxy, LogNormalMixture((0.15, 0.3), (0.6,)), smin) isa Vector{Float64}
        # the shift of a displaced diffusion, with its volatility
        shifted = ShiftedProcess(BlackScholesProcess(0.2), 0.1)
        sproxy, srep = check_model(AnalyticMethod(), shifted, (:σ, :α), (σ = (0.15, 0.3), α = (0.0, 0.3), box_lm...), [(σ = 0.17, α = 0.05), (σ = 0.27, α = 0.22)], AnalyticMethod(); atol = 1e-6, tol = 1e-8, maxdegree = 64)
        @info "ShiftedProcess(BlackScholesProcess) over (σ, α)" srep
        # another inner model, with the same parameter names, is another model
        @test_throws ArgumentError price(sproxy, ShiftedProcess(BachelierProcess(0.2), 0.1), smin)
        @test_throws DomainError price(sproxy, ShiftedProcess(BlackScholesProcess(0.2), 0.35), smin)
        sloss(x) = sum(abs2, price(sproxy, with_parameters(shifted, x), smin))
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
        p32 = init(ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.2f0, 0.4f0)), logmoneyness = (-0.4f0, 0.25f0)); maxdegree = 32), lnm32, und32, rf32; T = 1.0f0)
        @test eltype(price(p32, LogNormalMixture((0.15f0, 0.33f0), (0.6f0,)), EuropeanOptionSmile(1.0f0, Float32.(smin.K), smin.isCall))) == Float32
        # the errors of the API
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, nothing), box_lm...))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (η = (nothing, (0.4, 0.2)), box_lm...))
        @test_throws ArgumentError ChebyshevProxyMethod(AnalyticMethod(), (logmoneyness = ((-0.4, 0.25),),))
        # the dimensions: those of the box in its order, or params
        method(b, params...) = isempty(params) ? ChebyshevProxyMethod(AnalyticMethod(), b) : ChebyshevProxyMethod(AnalyticMethod(), b; params = only(params))
        @test FinancialChebyshev.proxy_dimensions(method(mixbox, ((:λ, 1),))) == ((:λ, 1),)
        @test_throws ArgumentError method(mixbox, (:η,))          # a tuple: name an element
        @test_throws ArgumentError method(mixbox, (:η, 2))        # two names, 2 is not one
        @test_throws ArgumentError method(mixbox, ((:η, 3),))     # no third element
        @test_throws ArgumentError method(mixbox, ((:η, 1),))     # no bounds for η[1]
        @test_throws ArgumentError method(box, ((:σ, 1),))
        # the box against the model
        @test_throws ArgumentError init(method((η = ((0.2, 0.4),), box_lm...)), lnm, und, rf)
        @test_throws ArgumentError init(method((η = (0.2, 0.4), box_lm...)), lnm, und, rf)
        @test_throws ArgumentError init(method((σ = ((0.2, 0.4),), box_lm...)), BlackScholesProcess(0.2), und, rf)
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
            ChebyshevProxyMethod(unseeded, box)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("reseed", err.msg)
    end

    proxy = init(ChebyshevProxyMethod(AnalyticMethod(), box; tol = 1e-9, maxdegree = 64), BlackScholesProcess(0.2), und, rf; T = T)

    @testset "DomainError outside the box, ArgumentError on other inputs" begin
        @test_throws DomainError price(proxy, BlackScholesProcess(0.6), EuropeanOption(T, 100.0))
        @test_throws DomainError price(proxy, BlackScholesProcess(0.05), smile)
        @test_throws DomainError price(proxy, BlackScholesProcess(0.2), EuropeanOption(T, 200.0))
        @test_throws DomainError price(proxy, BlackScholesProcess(0.2), EuropeanOptionSmile(T, [100.0, 50.0], [true, true]))
        @test_throws ArgumentError price(proxy, VarianceGammaProcess(0.2, -0.1, 0.2), EuropeanOption(T, 100.0))
    end

    @testset "smile vs points, calls and puts" begin
        for σ in (0.12, 0.25, 0.41)
            model = BlackScholesProcess(σ)
            points = [price(proxy, model, EuropeanOption(T, K, c)) for (K, c) in zip(smile.K, smile.isCall)]
            @test price(proxy, model, smile) ≈ points rtol = 1e-12 atol = 1e-12
            @test points ≈ closed_form(σ, und, rf, smile) atol = 1e-7
        end
    end

    @testset "gradients: ForwardDiff and Zygote vs finite differences" begin
        model0 = BlackScholesProcess(0.2)
        target = closed_form(0.23, und, rf, smile)
        loss_smile(x) = sum(abs2, price(proxy, with_parameters(model0, x), smile) .- target)
        loss_points(x) = sum(abs2, [price(proxy, with_parameters(model0, x), EuropeanOption(T, K, c)) for (K, c) in zip(smile.K, smile.isCall)] .- target)
        for loss in (loss_smile, loss_points), x in ([0.3], [0.17])
            g = fd(loss, x)
            @test ForwardDiff.gradient(loss, x) ≈ g rtol = 1e-6
            @test Zygote.gradient(loss, x)[1] ≈ g rtol = 1e-6
        end
        # the rule of the smile kernel in two parameter dimensions and in the log-moneyness
        mc = MonteCarloConfiguration(5_000, 1; seed = 2)
        vgproxy = init(ChebyshevProxyMethod(mc, (σ = (0.15, 0.3), θ = (-0.2, 0.0), logmoneyness = (-0.3, 0.2)); maxdegree = 8), VarianceGammaProcess(0.2, -0.1, 0.2), und, rf; T = T)
        sm = EuropeanOptionSmile(T, F .* exp.([-0.2, -0.05, 0.1]), [true, false, true])
        vgloss(x) = sum(abs2, price(vgproxy, with_parameters(VarianceGammaProcess(0.2, -0.1, 0.2), [x[1], x[2], 0.2]), sm))
        x = [0.21, -0.07]
        g = fd(vgloss, x)
        @test ForwardDiff.gradient(vgloss, x) ≈ g rtol = 1e-6
        @test Zygote.gradient(vgloss, x)[1] ≈ g rtol = 1e-6
        slice = slice_of(vgproxy, T)
        xθ, xk = (0.3, -0.4), [-0.9, 0.1, 0.75]
        f(xs) = sum(abs2, FinancialChebyshev.smile_values(slice, (xs[1], xs[2]), xs[3:end], [true, false, true]))
        @test Zygote.gradient(f, vcat(collect(xθ), xk))[1] ≈ fd(f, vcat(collect(xθ), xk)) rtol = 1e-7
        # the rules of an option and of a smile, in the parameters, the strikes, the spot, the rate and the dividend
        g(y, payoff) = sum(abs2, solve(with_market(with_model(vgproxy, with_parameters(VarianceGammaProcess(0.2, -0.1, 0.2), [y[1], y[2], 0.2])), Underlying(y[3], y[4]), ZeroRate(y[5])), payoff(y)))
        y = [0.22, -0.13, 97.0, 0.02, 0.03, 95.0, 100.0, 104.0]
        for payoff in (y -> EuropeanOption(T, y[6]), y -> EuropeanOption(T, y[8], false), y -> EuropeanOptionSmile(T, y[6:8], [true, false, true]))
            @test Zygote.gradient(y -> g(y, payoff), y)[1] ≈ ForwardDiff.gradient(y -> g(y, payoff), y) rtol = 1e-10
        end
    end

    # the parameters through with_model, and the spot, the dividend and the rate through with_market
    @testset "Mooncake and Enzyme" begin
        vgbox = (σ = (0.15, 0.3), θ = (-0.2, 0.0), logmoneyness = (-0.6, 0.5))
        vg = VarianceGammaProcess(0.2, -0.1, 0.2)
        plan = init(ChebyshevProxyMethod(CosMethod(256), vgbox; maxdegree = (16, 16, 64)), vg, und, rf; T = [0.5, T])
        surface = FinancialMonteCarlo.EuropeanOptionSurface([0.5, T], [smin.K, smin.K], [smin.isCall, smin.isCall])
        f(x, plan, payoff) = sum(abs2, solve(with_market(with_model(plan, VarianceGammaProcess(x[1], x[2], 0.2)), Underlying(x[3], x[4]), ZeroRate(x[5])), payoff))
        x = [0.21, -0.07, 104.0, 0.015, 0.03]
        backends = (AutoEnzyme(mode = Enzyme.Reverse), AutoEnzyme(mode = Enzyme.Forward), AutoMooncake(; config = nothing), AutoMooncakeForward(; config = nothing))
        # the kernel of a single option, and that of the smiles behind the surface
        for payoff in (EuropeanOption(T, 95.0, false), surface)
            reference = ForwardDiff.gradient(x -> f(x, plan, payoff), x)
            @test reference ≈ fd(x -> f(x, plan, payoff), x) rtol = 1e-6
            @test Zygote.gradient(x -> f(x, plan, payoff), x)[1] ≈ reference rtol = 1e-10
            for backend in backends
                @test DI.gradient(f, backend, x, DI.Constant(plan), DI.Constant(payoff)) ≈ reference rtol = 1e-10
            end
        end
    end

    # The list of src/constants.jl against the @non_differentiable marks and the rules that the extensions define from it: a
    # function marked and not listed is a constant for Zygote alone, Enzyme and Mooncake would differentiate it (#23)
    @testset "Constants for differentiation" begin
        constants = FinancialChebyshev.CONSTANTS
        @test allunique(constants)
        # the function of a rule, from the type at the given position of its signature
        rule_function(method, position) = Base.unwrap_unionall(method.sig).parameters[position].instance
        # @non_differentiable defines an frule, which the package writes for no other function (a second one, for keyword arguments, is of Core.kwcall)
        frule = FinancialChebyshev.ChainRulesCore.frule
        is_mark(m) = m.module === FinancialChebyshev && Base.unwrap_unionall(m.sig).parameters[1] === typeof(frule)
        @test Set(rule_function(m, 3) for m in methods(frule) if is_mark(m)) == Set(constants)
        enzyme_extension = Base.get_extension(FinancialChebyshev, :FinancialChebyshevEnzymeCoreExt)
        @test Set(rule_function(m, 2) for m in methods(Enzyme.EnzymeRules.inactive) if m.module === enzyme_extension) == Set(constants)
        @testset "Mooncake, $mode" for mode in (Mooncake.ForwardMode, Mooncake.ReverseMode)
            @test all(f -> Mooncake.is_primitive(Mooncake.DefaultCtx, mode, Tuple{typeof(f), Float64}, Base.get_world_counter()), constants)
        end
    end

    @testset "Float32" begin
        box32 = (σ = (0.1f0, 0.5f0), logmoneyness = (-0.5f0, 0.3f0))
        und32, rf32 = Underlying(100.0f0, 0.01f0), ZeroRate(0.02f0)
        proxy32 = init(ChebyshevProxyMethod(AnalyticMethod(), box32; maxdegree = 32), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        sm32 = EuropeanOptionSmile(1.0f0, Float32.(smile.K), smile.isCall)
        p32 = price(proxy32, BlackScholesProcess(0.25f0), sm32)
        @test eltype(p32) == Float32
        @test p32 ≈ closed_form(0.25, und, rf, smile) atol = 1e-2
        @test price(proxy32, BlackScholesProcess(0.25f0), EuropeanOption(1.0f0, 100.0f0)) isa Float32
        g32 = ForwardDiff.gradient(x -> sum(price(proxy32, with_parameters(BlackScholesProcess(0.2f0), x), sm32)), [0.25f0])
        @test eltype(g32) == Float32
        @test Zygote.gradient(x -> sum(price(proxy32, with_parameters(BlackScholesProcess(0.2f0), x), sm32)), [0.25f0])[1] ≈ g32 rtol = 1e-4
        # a Float32 Monte Carlo inner method
        mcproxy32 = init(ChebyshevProxyMethod(MonteCarloConfiguration(10_000, 1), box32; maxdegree = 16), BlackScholesProcess(0.2f0), und32, rf32; T = 1.0f0)
        @test eltype(price(mcproxy32, BlackScholesProcess(0.25f0), sm32)) == Float32
    end
end
