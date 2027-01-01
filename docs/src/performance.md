# When a proxy is worth it

A proxy is worth it when one price of your method takes a millisecond or more, and you need more prices than the fit does.

## The time of a smile

In a test with 12 strikes in Black–Scholes, a simulation with 100,000 paths took 2 ms. The proxy took from 0.5 μs to 7 μs, from degree 8 to degree 32. The formula took 0.5 μs.

![Time of a smile by simulation, with the proxy and with the formula](assets/figures/times-light.svg)![Time of a smile by simulation, with the proxy and with the formula](assets/figures/times-dark.svg)

```@example performance
Main.DocumentationFigures.measured_note()  # hide
```

So against a simulation the proxy wins by a factor of hundreds, and against a formula it does not win. A model with paths in many steps is slower to simulate, and then the gain is larger.

## The cost of the fit

The fit calls your pricer once for each combination of the parameters. With degree 8 that is 9 calls for one parameter, 81 for two and 729 for three. The strikes cost no more calls. A few more calls set the tolerance and check the error.

## The error

The error gets smaller by about the same factor with each degree. The picture has the largest error over the whole box, for volatilities from 10% to 50%:

![Largest price error by degree, with a formula and with a simulation inside](assets/figures/convergence-light.svg)![Largest price error by degree, with a formula and with a simulation inside](assets/figures/convergence-dark.svg)

- **With a formula inside**, the error falls until it reaches the rounding of the computer
- **With a simulation inside**, it then falls slowly, because the price of a fixed set of paths has small kinks. This error is still far below that of the simulation

In the test above the implied volatility was 71 to 72 basis points from the true one at every degree, because that was the error of the simulation. From degree 16 the proxy added less than 5. For a better price use more paths, and not a higher degree.

[Chebyshev interpolation of prices](theory.md) has the reasons for both lines.
