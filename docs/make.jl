using Documenter, FinancialChebyshev, FinancialMonteCarlo
# The figures and one table are computed with the package at build time (figures.jl), in a module of their own.
module DocumentationFigures
include(joinpath(@__DIR__, "figures.jl"))
end
DocumentationFigures.convergence_figures()
makedocs(format = Documenter.HTML(prettyurls = get(ENV, "CI", nothing) == "true", canonical = "https://rcalxrc08.github.io/FinancialChebyshev.jl/", assets = ["assets/figures.css", "assets/style.css", "assets/site.css", "assets/home.css", "assets/theme.js", "assets/page.js"], edit_link = "main"), repo = Remotes.GitHub("rcalxrc08", "FinancialChebyshev.jl"), sitename = "FinancialChebyshev.jl", modules = [FinancialChebyshev], checkdocs = :exports, pages = ["Home" => "index.md", "Guides" => ["Using the proxy" => "guide.md", "Accuracy and speed" => "performance.md"], "Theory" => ["Chebyshev interpolation of prices" => "theory.md"], "Reference" => ["API" => "api.md"]])
