# Documentation design

_The Documenter site: who reads it, what each page is for, how it looks._ (Layer 3 reference: stable facts, loaded only when a stage CONTEXT.md lists it.)

## The reader

A quant who calibrates a model that only a simulation prices, and waits for it. They know what a smile is, and do not have to know what a Chebyshev polynomial is.

What the package does, in the order the home page shows it, each with code and its result:

1. It wraps the method that they already use, for any model with one asset.
2. It measures its own error.
3. The same fit serves another market, and can be differentiated.

## The pages

One job for each page ([Diataxis](https://diataxis.fr)). `make.jl` has their order.

| Page | The question it answers |
|:--|:--|
| `index.md` | What is it, and is it for me? |
| `guide.md` | How do I choose the box, fit, read the error, differentiate and calibrate? |
| `performance.md` | Is it worth it for my pricer, and how large is the error? |
| `theory.md` | Why is it right? All the mathematics, with its proofs |
| `api.md` | Reference |

## Rules for the content and the look

They are those of FinancialCalibrator.jl, in its `references/docs_design.md`: the answer first, plain English, no internal names nor issue numbers, a table only for a lookup with two or three columns, one picture on the home page. For this package:

- The word is "proxy" for the fitted polynomial, and "your pricer" for the method inside.
- Say on every page that decides something that the proxy copies the error of its pricer.
- A statement of the theory is `!!! theorem "…"`, and its proof `!!! details "Proof"`. Every one cites its source.

## How it is built

- `figures.jl` draws the picture of the home page (an SVG written by hand, from the variables of its `@example` block, with the simulation as dots), the errors by degree, and the table of the rate in the volatility, which it also asserts.
- The measured times are in `src/assets/measurements.toml`, with the date. They are those of the prototype: replace them with the package's own when they are measured.
- The `julia` blocks of `guide.md` (differentiation, calibration) are run by hand, because their packages are not in `docs/Project.toml`.
- `style.css`, `site.css`, `home.css`, `figures.css`, `theme.js` and `page.js` are identical in the docs of all the rcalxrc08 packages: edit them together.
- Local preview: `CI=true julia --project=docs docs/make.jl`, two minutes, then serve `docs/build` over HTTP. `DeployPage.yml` publishes the site from Actions.
