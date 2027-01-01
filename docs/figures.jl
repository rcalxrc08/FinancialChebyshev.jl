# Figures of the documentation, computed with the package at build time and saved as SVG in src/assets/figures, in a
# light and a dark variant: the stylesheet assets/figures.css shows the one of the theme of the reader.
using FinancialChebyshev, FinancialClosedForms, FinancialMonteCarlo, Markdown, Plots, Printf, TOML
# GR draws without a display on the CI runner
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
gr()

const FIGURES = mkpath(joinpath(@__DIR__, "src", "assets", "figures"))

# The palette of the figures, in the order of its use: blue, teal, amber; `quiet` for the marks that are context. The diverging
# pair is blue below zero and amber above. The light variants are darker steps of the same hues.
const THEMES = (light = (series = ["#2563d9", "#0a8a6f", "#b86e0b"], quiet = "#a7adb8", ring = "#ffffff", text = "#1f2328", muted = "#5b6470", axis = "#b9b4ab", grid = "#e6e3de", floor = "#f3f1ec", mesh = ["#dfe5f0", "#8fa9d6"], diverging = ["#2563d9", "#f1efeb", "#c47a12"], ramp = ["#9db8ec", "#2563d9", "#12306b"]), dark = (series = ["#4f8cff", "#00d4aa", "#ffb84d"], quiet = "#5a6684", ring = "#0b1020", text = "#f5f7fa", muted = "#a0aec0", axis = "#3a4466", grid = "#252d47", floor = "#151b2e", mesh = ["#1b2442", "#3d5596"], diverging = ["#4f8cff", "#1d2540", "#ffb84d"], ramp = ["#c3d6ff", "#4f8cff", "#2b4a8c"]))
# The second encoding of the series, for a reader who does not see the colours
const MARKERS = [:circle, :rect, :utriangle]

# 760 points wide, the column of the text: on a phone a figure scrolls inside its frame instead of getting too small to read (site.css)
function base_plot(theme; kwargs...)
    return plot(; size = (760, 430), background_color = :transparent, foreground_color_text = theme.muted, foreground_color_guide = theme.muted, foreground_color_axis = theme.axis, foreground_color_border = theme.axis, foreground_color_legend = nothing, legend_background_color = :transparent, legendfontcolor = theme.text, titlefontcolor = theme.text, gridcolor = theme.grid, gridalpha = 1, gridlinewidth = 1, framestyle = :axes, fontfamily = "sans-serif", titlefontsize = 11, guidefontsize = 10, tickfontsize = 9, legendfontsize = 10, titlelocation = :left, left_margin = 3Plots.mm, bottom_margin = 3Plots.mm, kwargs...)
end

function save_themes(draw, name)
    for (theme_name, theme) in pairs(THEMES)
        savefig(draw(theme), joinpath(FIGURES, "$name-$theme_name.svg"))
    end
end

# The @example blocks of a page, run in a module of their own up to the one that defines `last_name`, so that a figure
# shows the data of the page without a copy of its code. The bindings are newer than this function: they are read in
# the latest world.
function page_module(page_name, block_name, last_name)
    page = read(joinpath(@__DIR__, "src", page_name), String)
    # not the name of the block alone: a page may give it to a variable, and a module has its own name as a constant
    example = Module(Symbol(block_name, :_page))
    for block in eachmatch(Regex("```@example $block_name\\r?\\n(.*?)```", "s"), page)
        Base.include_string(example, block.captures[1])
        Base.invokelatest(isdefined, example, last_name) && break
    end
    return example
end
"The variables `names` of a page, as a named tuple."
from_page(page, names...) = Base.invokelatest(() -> NamedTuple{names}(map(name -> getfield(page, name), names)))

# The picture of the home page, an SVG written by hand, from the variables of the @example block of index.md: the lines are its
# prices, by the proxy, and the dots are the simulation at every sixth strike, both as implied volatilities.
function hero_svg(theme, page, simulated)
    W, H, left, right, top, bottom = 960, 720, 84, 800, 60, 630
    forward = 100 * exp(0.02 - 0.01)
    shown = 1:6:length(page.strikes)
    vol(K, price) = FinancialChebyshev.blsimpv(100.0, K, 0.02, 1.0, price, 0.01, K > 100)
    lines = [vol.(page.strikes, prices) for prices in page.prices]
    dots = [vol.(page.strikes[shown], prices[shown]) for prices in simulated]
    low, high = floor(20 * minimum(minimum, lines)) / 20, ceil(20 * maximum(maximum, lines)) / 20
    px(K) = left + (K - 70) / 60 * (right - left)
    py(v) = bottom - (v - low) / (high - low) * (bottom - top)
    label(x, y, s; size = 20, colour = theme.muted, anchor = "middle") = @sprintf("<text x=\"%.1f\" y=\"%.1f\" fill=\"%s\" font-size=\"%d\" text-anchor=\"%s\">%s</text>", x, y, colour, size, anchor, s)
    io = IOBuffer()
    print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$W" height="$H" viewBox="0 0 $W $H" font-family="system-ui, -apple-system, Segoe UI, Roboto, sans-serif">""")
    print(io, label(left - 60, 32, "implied volatility"; anchor = "start"))
    for v = low:0.05:(high+0.001)
        print(io, @sprintf("<line x1=\"%d\" x2=\"%d\" y1=\"%.1f\" y2=\"%.1f\" stroke=\"%s\"/>", left, right, py(v), py(v), theme.grid), label(left - 12, py(v) + 7, "$(round(Int, 100v))%"; anchor = "end"))
    end
    for K = 70:10:130
        print(io, label(px(K), bottom + 34, string(K)))
    end
    print(io, label((left + right) / 2, bottom + 72, "strike, for a spot of 100"))
    for (k, colour) in enumerate((theme.series[1], theme.series[2], theme.series[3]))
        points = join((@sprintf("%.1f,%.1f", px(K), py(v)) for (K, v) in zip(page.strikes, lines[k])), " ")
        print(io, "<polyline points=\"$points\" fill=\"none\" stroke=\"$colour\" stroke-width=\"4\" stroke-linejoin=\"round\"/>")
        for (K, v) in zip(page.strikes[shown], dots[k])
            print(io, @sprintf("<circle cx=\"%.1f\" cy=\"%.1f\" r=\"8\" fill=\"%s\" stroke=\"%s\" stroke-width=\"3\"/>", px(K), py(v), colour, theme.ring))
        end
        print(io, label(right + 14, py(last(lines[k])) + 7, "jump " * replace(@sprintf("%+d%%", round(Int, 100 * page.mean_jumps[k])), "-" => "−"); anchor = "start", colour = theme.text))
    end
    print(io, "</svg>")
    return String(take!(io))
end
let page = from_page(page_module("index.md", "home", :prices), :und, :rate, :simulation, :strikes, :smile, :mean_jumps, :prices)
    simulated = [pricer(MertonProcess(0.15, 0.5, μ, 0.1), page.und, page.rate, page.simulation, page.smile) for μ in page.mean_jumps]
    for (name, theme) in pairs(THEMES)
        write(joinpath(FIGURES, "hero-$name.svg"), hero_svg(theme, page, simulated))
    end
end

# ---------- The time of a smile ----------

const MEASURED = TOML.parsefile(joinpath(@__DIR__, "src", "assets", "measurements.toml"))
measured_note() = HTML("<p class=\"fc-machine\">Measured on $(MEASURED["measured"]), $(MEASURED["machine"]).</p>")
time_text(t) = t < 1000 ? @sprintf("%.3g μs", t) : @sprintf("%.3g ms", t / 1000)

"Horizontal bars with their value at the end: no axis, a colour for each bar."
function bars(theme, names, values; title, colors, text_of = time_text, kwargs...)
    n = length(names)
    p = base_plot(theme; title, legend = false, grid = false, xticks = false, xaxis = false, yticks = (1:n, names), yflip = true, ylims = (0.4, n + 0.6), xlims = (0, 1.35 * maximum(values)), tickfontsize = 10, kwargs...)
    bar!(p, 1:n, values; orientation = :horizontal, bar_width = 0.5, color = colors, linewidth = 0)
    for (i, x) in enumerate(values)
        annotate!(p, muladd(0.02, maximum(values), x), i, text(text_of(x), 10, theme.text, :left))
    end
    return p
end

let smile = MEASURED["smile"], names = smile["names"]
    save_themes("times") do theme
        bars(theme, names, smile["times"]; title = "Time of a smile of 12 strikes", colors = [startswith(n, "proxy") ? theme.series[1] : theme.quiet for n in names], size = (760, 250), left_margin = 10Plots.mm)
    end
end

# ---------- The error ----------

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

# Exponential convergence for a closed form, and the slower part of a Monte Carlo inner pricer with the same random numbers at every node.
function convergence_figures()
    degrees = 4:4:32
    exact = [proxy_error(AnalyticMethod(), (0.1, 0.5), n) for n in degrees]
    simulated = [proxy_error(MonteCarloConfiguration(20_000, 1; seed = 0), (0.1, 0.5), n) for n in degrees]
    for (theme_name, theme) in pairs(THEMES)
        p = base_plot(theme; title = "Largest price error of the proxy, spot 100", xlabel = "degree", yscale = :log10, xticks = degrees, legend = :topright)
        plot!(p, degrees, simulated; label = "with a simulation inside, 20,000 paths", color = theme.series[3], linewidth = 2, marker = :utriangle, markersize = 5, markerstrokewidth = 0)
        plot!(p, degrees, exact; label = "with a formula inside", color = theme.series[1], linewidth = 2, marker = :circle, markersize = 5, markerstrokewidth = 0)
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
        @sprintf("| ``[%g, %g]`` | %.2f | %.2f |", a, b, ρ, rate)
    end
    header = "| volatilities | ``\\rho^*`` | measured factor |\n|:--|:--|:--|"
    return Markdown.parse(join([header; collect(rows)], "\n"))
end
convergence_figures()
