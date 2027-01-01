using Documenter, FinancialChebyshev, FinancialMonteCarlo
# figures.jl computes the figures and one table with the package, in a module of their own, and runs the @example block of the home page for its picture.
module DocumentationFigures
include(joinpath(@__DIR__, "figures.jl"))
end
makedocs(format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", canonical = "https://rcalxrc08.github.io/FinancialChebyshev.jl/", assets = ["assets/figures.css", "assets/style.css", "assets/site.css", "assets/home.css", "assets/theme.js", "assets/page.js"], edit_link = "main"), repo = Remotes.GitHub("rcalxrc08", "FinancialChebyshev.jl"), sitename = "FinancialChebyshev.jl", modules = [FinancialChebyshev], checkdocs = :exports, pages = [
    "Home" => "index.md",
    "Guides" => ["Fit and use a proxy" => "guide.md", "When a proxy is worth it" => "performance.md"],
    "Explanation" => ["Chebyshev interpolation of prices" => "theory.md"],
    "Reference" => ["API" => "api.md"],
])
