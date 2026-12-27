# Figures and tables of the documentation, computed with the package at build time. The figures are saved as SVG in src/assets/figures, in a light and a dark variant: the stylesheet assets/figures.css shows the one of the theme
# of the reader. The palette and the base plot are those of the other sites.
using Plots, Markdown, Printf, FinancialChebyshev, FinancialMonteCarlo, FinancialClosedForms
# GR draws without a display on the CI runner
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
gr()

const FIGURES = mkpath(joinpath(@__DIR__, "src", "assets", "figures"))
const THEMES = (light = (series = ["#2563d9", "#0a8a6f", "#b86e0b", "#0b7fb3", "#2f8a3c", "#c2456e"], text = "#1f2328", muted = "#5b6470", axis = "#b9b4ab", grid = "#e6e3de"), dark = (series = ["#4f8cff", "#00d4aa", "#ffb84d", "#38cfff", "#7ee787", "#ff6b9d"], text = "#f5f7fa", muted = "#a0aec0", axis = "#3a4466", grid = "#252d47"))

function base_plot(theme; kwargs...)
    return plot(; size = (760, 430), background_color = :transparent, foreground_color_text = theme.muted, foreground_color_guide = theme.muted, foreground_color_axis = theme.axis, foreground_color_border = theme.axis, foreground_color_legend = nothing, legend_background_color = :transparent, legendfontcolor = theme.text, titlefontcolor = theme.text, gridcolor = theme.grid, gridalpha = 1, gridlinewidth = 1, framestyle = :axes, fontfamily = "sans-serif", titlefontsize = 12, guidefontsize = 10, tickfontsize = 9, legendfontsize = 9, titlelocation = :left, left_margin = 4Plots.mm, bottom_margin = 4Plots.mm, kwargs...)
end

const UND, RATE = Underlying(100.0, 0.01), ZeroRate(0.02)

"The largest price error of the proxy against its own inner pricer, for Black–Scholes on a box of volatilities at one year, between the nodes. A large `tol` accepts the first degree."
function proxy_error(inner, σ_box, degrees; logmoneyness = (-0.5, 0.3))
    method = ChebyshevProxyMethod(inner, (σ = σ_box, logmoneyness = logmoneyness); mindegree = degrees, maxdegree = degrees, tol = 1e30)
    plan = init(method, BlackScholesProcess(sum(σ_box) / 2), UND, RATE; T = 1.0)
    forward = 100 * exp(0.02 - 0.01)
    strikes = forward .* exp.(range(logmoneyness...; length = 41)[2:(end-1)])
    smile = EuropeanOptionSmile(1.0, strikes, strikes .>= forward)
    lower, upper = σ_box
    # points between the Chebyshev nodes, denser towards the lower end, where the price has its singularity
    volatilities = [lower + (upper - lower) * sinpi(j / 122)^2 for j = 1:60]
    return maximum(σ -> maximum(abs, solve(with_model(plan, BlackScholesProcess(σ)), smile) .- pricer(BlackScholesProcess(σ), UND, RATE, inner, smile)), volatilities)
end

# The hero: exponential convergence for a closed form, and the floor of a Monte Carlo inner pricer with the same random numbers at every node.
function convergence_figures()
    degrees = 4:4:32
    exact = [proxy_error(AnalyticMethod(), (0.1, 0.5), n) for n in degrees]
    simulated = [proxy_error(MonteCarloConfiguration(20_000, 1; seed = 0), (0.1, 0.5), n) for n in degrees]
    for (theme_name, theme) in pairs(THEMES)
        p = base_plot(theme; title = "Largest price error of the interpolant, spot 100", xlabel = "degree in each dimension", yscale = :log10, xticks = degrees, legend = :topright)
        plot!(p, degrees, simulated; label = "of a Monte Carlo pricer, 20 000 paths", color = theme.series[3], linewidth = 2, marker = :utriangle, markersize = 5, markerstrokewidth = 0)
        plot!(p, degrees, exact; label = "of a closed form", color = theme.series[1], linewidth = 2, marker = :circle, markersize = 5, markerstrokewidth = 0)
        savefig(p, joinpath(FIGURES, "convergence-$theme_name.svg"))
    end
end

"The factor by which the error falls per degree in σ, measured, against the parameter ρ of the ellipse that touches σ = 0."
function rate_table()
    rows = map(((0.05, 0.5), (0.1, 0.5), (0.2, 0.5))) do (a, b)
        ρ = (sqrt(b) + sqrt(a)) / (sqrt(b) - sqrt(a))
        errors = [proxy_error(AnalyticMethod(), (a, b), (n, 48)) for n in (8, 12, 16)]
        rate = (errors[1] / errors[3])^(1 / 8)
        @assert 0.6ρ < rate < 1.4ρ "the rate on ($a, $b)"
        @sprintf("| ``[%g, %g]`` | %.2f | %.2f | %.0e | %.0e | %.0e |", a, b, ρ, rate, errors...)
    end
    header = "| box of ``\\sigma`` | ``\\rho^*`` | error ratio per degree | ``n = 8`` | ``n = 12`` | ``n = 16`` |\n|:--|:--|:--|:--|:--|:--|"
    return Markdown.parse(join([header; collect(rows)], "\n"))
end
