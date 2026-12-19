# Documentation

## Inputs

| Load | Why |
|:--|:--|
| `make.jl` | the pages, the module, `canonical = "https://rcalxrc08.github.io/FinancialChebyshev.jl/"`, `checkdocs = :exports` |
| `src/index.md` | home: what the proxy does, installation |
| `src/theory.md` | Chebyshev points, the Bernstein-ellipse bound with its proof sketched, tensor grids, analyticity of option prices, Monte Carlo inner pricers (common random numbers, the plateau rule), the choice of the degrees, Clenshaw, derivatives, the vol error |
| `src/guide.md` | usage: `@example` blocks run at build time with FinancialClosedForms' `AnalyticMethod` (fast); the Monte Carlo and AD examples are not run |
| `src/performance.md` | the prototype's measurements (FinancialCalibrator.jl#71), with their source and setting; not timed at build time |
| `src/api.md` | the exported names |
| `src/assets/*.css`, `dark.js` | the design shared with the other sites (copied from FinancialClosedForms.jl: keep them in sync) |

## Process

- Formulas in ```` ```math ```` blocks and ` ``x`` ` inline (Documenter); every statement of the theory page cites its source.
- Measured numbers say where they come from; replace the prototype's with the package's own when they are measured.

## Outputs

`julia --project=docs docs/make.jl` builds `docs/build`; `.github/workflows/DeployPage.yml` publishes it with GitHub
Pages (source "GitHub Actions") on every push to `main`. Live since 2026-12-19 (maintainer's choice).
