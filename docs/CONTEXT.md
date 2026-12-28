# Documentation

## Inputs

| Load | Why |
|:--|:--|
| `make.jl` | the pages, the module, `canonical = "https://rcalxrc08.github.io/FinancialChebyshev.jl/"`, `checkdocs = :exports` |
| `figures.jl` | the hero figure (error against degree, a closed form and a Monte Carlo pricer) and the table of the rate in `σ`, computed at build time |
| `src/index.md` | home: quick start, the mathematics in short, what the proxy does |
| `src/theory.md` | Chebyshev points, the Bernstein-ellipse bound with its proof, tensor grids, analyticity of option prices, the rate `ρ*` for Black–Scholes and its check, Monte Carlo inner pricers (common random numbers, the plateau rule), the choice of the degrees, Clenshaw, derivatives, the vol error |
| `src/guide.md` | usage: `@example` blocks run at build time with FinancialClosedForms' `AnalyticMethod` (fast); the Monte Carlo and AD examples are not run |
| `src/performance.md` | the prototype's measurements (FinancialCalibrator.jl#71), with their source and setting; not timed at build time |
| `src/api.md` | the exported names |
| `src/assets/*` | the design shared with the other sites |

## Process

- The design is shared by the docs of all the rcalxrc08 packages (identical copies of `src/assets/{style,site,home,figures}.css`, `theme.js` (the theme of the system, unless the reader picks one), `page.js`: edit them together). Its rules (2026-12-28): text at about 75 characters a
  line, code, tables, figures and formulas across the column (lines of code up to about 90 characters, or they scroll); one colour for links, inline code without colour; no numbers, chips or strips of links by hand (`page.js` lists the
  sections of a page on the right of a wide screen); table headers as they are written, never in capitals; statements as `!!! theorem "…"` or `!!! definition "…"`, a long proof or table as `!!! details "…"`; the home page is what it
  is, how to start, the mathematics in short, then the rest.
- Formulas in ```` ```math ```` blocks and ` ``x`` ` inline (Documenter); every statement of the theory page cites its source.
- Measured numbers say where they come from; replace the prototype's with the package's own when they are measured.

## Outputs

`julia --project=docs docs/make.jl` builds `docs/build`; `.github/workflows/DeployPage.yml` publishes it with GitHub
Pages (source "GitHub Actions") on every push to `main`, and builds a pull request that changes the docs (artifact `docs-preview`). Live since 2026-12-19 (maintainer's choice).
