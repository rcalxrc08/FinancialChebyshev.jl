# Documentation

## Inputs

| Load | Why |
|:--|:--|
| `make.jl` | the pages, the module, `canonical = "https://rcalxrc08.github.io/FinancialChebyshev.jl/"`, `checkdocs = :exports` |
| `references/docs_design.md` | the reader, the job of each page, the rules of the text and of the look |
| `figures.jl` | the picture of the home page, the errors by degree, and the table of the rate in `σ`, computed at build time |
| `src/index.md` | home: the code and its picture, what the proxy does, when it is for you |
| `src/guide.md` | the box, prices, the report, a simulation inside, derivatives, calibration, tuple parameters, errors |
| `src/performance.md` | the time of a smile (`src/assets/measurements.toml`, the prototype's measurements), the cost of the fit, the error |
| `src/theory.md` | Chebyshev points, the Bernstein-ellipse bound with its proof, tensor grids, analyticity of option prices, the rate `ρ*` for Black–Scholes and its check, Monte Carlo inner pricers (common random numbers, the plateau rule), the choice of the degrees, Clenshaw, derivatives, the vol error |
| `src/api.md` | the exported names |
| `src/assets/*` | the design shared with the other sites |

## Process

- The text, the look and how each part is built follow `references/docs_design.md`.
- Formulas in ```` ```math ```` blocks and ` ``x`` ` inline (Documenter); every statement of the theory page cites its source.
- Measured numbers say where they come from; replace the prototype's with the package's own when they are measured.

## Outputs

`julia --project=docs docs/make.jl` builds `docs/build`; `.github/workflows/DeployPage.yml` publishes it with GitHub
Pages (source "GitHub Actions") on every push to `main`, and builds a pull request that changes the docs (artifact `docs-preview`). Live since 2026-12-19 (maintainer's choice).
