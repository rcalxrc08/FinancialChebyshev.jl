# Benchmarks

The suite that AirspeedVelocity.jl compares on every pull request (D-013).

## Inputs

| Load | Why |
|:--|:--|
| `benchmarks.jl` | `SUITE[case]`: the fit of a maturity, a smile of 12 strikes by the inner pricer and by the proxy, other parameters under the same smile, and its gradient with ForwardDiff, Zygote and Mooncake; the cases are Black-Scholes on the closed form and on a seeded Monte Carlo, and Merton in two parameters on `CosMethod` |
| `Project.toml` | its environment |

## Process

- **On a pull request** (`.github/workflows/Benchmark.yml`, the same file in every package of the author) AirspeedVelocity runs the suite of the branch
  on main and on the branch, one process each, and keeps one comment. The ratio is main over the branch: above one, the branch is faster. Against any other version, by hand:
  `gh workflow run Benchmark.yml --ref <branch> -f base=v0.2.1`, tables in the summary of the job.
- **A ratio beyond 20%** is measured again before it is believed: a version is one process on a shared runner, and processes differ by up to a third on
  the same code (rcalxrc08/FinancialFFT.jl#162). A wide ± is noise by itself (2.01 ± 2.7 on the same code, FinancialClosedForms.jl#13). Locally `ab_bench.py` of the kaimon-workflow tools runs the same suite, or a part of it, on
  two versions in alternating fresh processes.
- On a breaking release keep the previous version in the package's own `[compat]` of `Project.toml` here: AirspeedVelocity installs both versions in it.
- The tables of `docs/src/performance.md` are those of the prototype (2026-12-17, rcalxrc08/FinancialCalibrator.jl#71), not of this suite.

## Outputs

The comment of the pull request.
