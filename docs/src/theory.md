```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Theory</span> Why a polynomial can replace a pricer</p>
```

# Chebyshev interpolation of prices

```@raw html
<p class="fc-page-lede">Chebyshev interpolation of option prices in the model parameters and the log-moneyness: why it
converges exponentially for smooth pricers, what a Monte Carlo pricer changes, how the degrees are chosen, and how the
proxy is evaluated and differentiated.</p>
</div>
```

The idea is that of Gaß, Glau, Mahlstedt and Mair [1]. In a calibration the same pricer is called for many parameter
values of the same model, maturity and underlying. If the price is smooth in the parameters and in the strike, a
polynomial fitted once at a few well-chosen points reproduces it to high accuracy. The polynomial costs a few
microseconds to evaluate, where the pricer may take milliseconds (Monte Carlo) or more.

## Chebyshev polynomials and points

On ``[-1, 1]`` the Chebyshev polynomials are ``T_k(\cos\theta) = \cos(k\theta)``, so ``T_0 = 1``, ``T_1 = x`` and

```math
T_{k+1}(x) = 2x\,T_k(x) - T_{k-1}(x).
```

The Chebyshev points of degree ``n`` are the extrema of ``T_n``,

```math
x_j = \cos\frac{j\pi}{n}, \qquad j = 0, \dots, n,
```

which cluster towards the ends of the interval. An interval ``[a, b]`` is mapped to ``[-1, 1]`` by
``x = (2y - a - b) / (b - a)``. The interpolant ``p_n`` of ``f`` at these points is

```math
p_n(x) = \sum_{k=0}^{n} c_k T_k(x),
```

whose coefficients come from the values ``f(x_j)`` by a discrete cosine transform: ``O(n \log n)`` operations.
FinancialChebyshev uses FastChebInterp.jl for the transform, in one dimension and on tensor grids.

Two properties of these points make the method practical:

- **Stability.** Interpolation at Chebyshev points is well conditioned: the Lebesgue constant grows like
  ``\tfrac{2}{\pi}\log n``, against an exponential growth for equispaced points (Runge's phenomenon).
- **Nesting.** The points of degree ``n`` are among those of degree ``2n``, since ``\cos(j\pi/n) = \cos(2j\pi/2n)``.
  Doubling the degree reuses every price already computed: only the new nodes call the pricer.

## Exponential convergence for analytic functions

Let ``E_\rho`` be the Bernstein ellipse with foci ``\pm 1`` and semi-axes summing to ``\rho > 1``: the image of the
circle ``|z| = \rho`` under ``x = (z + z^{-1}) / 2``.

!!! theorem "Convergence of the interpolant (Trefethen [2], Theorems 8.1 and 8.2)"
    If ``f`` is analytic in the interior of ``E_\rho`` and bounded there by ``M``, then

    ```math
    |c_k| \le 2 M \rho^{-k}, \qquad \|f - p_n\|_\infty \le \frac{4 M \rho^{-n}}{\rho - 1}.
    ```

!!! details "Proof"
    With ``x = \cos\theta`` and ``z = e^{i\theta}``, for ``k \ge 1``,

    ```math
    c_k = \frac{2}{\pi} \int_0^\pi f(\cos\theta) \cos(k\theta)\, d\theta
        = \frac{1}{\pi i} \oint_{|z| = 1} f\!\left(\frac{z + z^{-1}}{2}\right) z^{-k-1}\, dz .
    ```

    The integrand is analytic in the annulus ``\rho^{-1} < |z| < \rho``, so the contour can be moved to ``|z| = s`` for any ``s < \rho``. There the integrand is bounded by ``M s^{-k-1}`` and the contour has length ``2\pi s``, so
    ``|c_k| \le 2 M s^{-k}``; let ``s \to \rho``.

    The interpolant differs from the truncated series only by aliasing: at the points ``x_j`` the polynomial ``T_{2mn \pm k}`` takes the values of ``T_k``, so ``p_n`` adds every coefficient of degree above ``n`` onto one of degree at most
    ``n``. Hence

    ```math
    \|f - p_n\|_\infty \le 2 \sum_{k > n} |c_k| \le 4 M \sum_{k > n} \rho^{-k} = \frac{4 M \rho^{-n}}{\rho - 1}.
    ```

Two consequences shape the method:

- the error falls geometrically with the degree, at a rate set by how far ``f`` extends analytically off the
  interval: a price that is analytic in a wide neighbourhood of the box needs a low degree;
- the trailing coefficients estimate the error: since ``|c_k|`` decays like ``\rho^{-k}``, the last ones bound the sum of
  the neglected ones up to a factor ``1 / (\rho - 1)``. The fit stops on this estimate.

### Several dimensions

On a box ``\prod_i [a_i, b_i]`` the interpolant is a tensor product,

```math
p(x_1, \dots, x_d) = \sum_{k_1 = 0}^{n_1} \cdots \sum_{k_d = 0}^{n_d} c_{k_1 \dots k_d}\, T_{k_1}(x_1) \cdots T_{k_d}(x_d),
```

interpolating ``f`` on the grid of Chebyshev points of each dimension. If ``f`` is analytic in a product of Bernstein
ellipses ``E_{\rho_1} \times \dots \times E_{\rho_d}`` and bounded there by ``M``, the error is of order
``M \sum_i \rho_i^{-n_i}`` up to constants (Gaß et al. [1], Section 2, give them): each dimension converges at
its own rate, so each gets its own degree. The cost of the fit is the number of grid nodes, ``\prod_i (n_i + 1)``: a full
tensor grid is practical for three or four dimensions (sparse grids and tensor trains for more: issue #4).

## Option prices are analytic

Gaß et al. [1] give conditions under which a European price is analytic in the parameters and the strike: they hold
when the characteristic function of the log-price is analytic in the parameters, with bounds uniform on the box
(Black–Scholes, Merton, Kou, Variance Gamma, NIG, Heston on suitable boxes). The payoff ``(S_T - K)^+`` has a kink in
``S_T``, but the expectation smooths it: the price is a smooth function of ``K`` as soon as ``S_T`` has a smooth density.

### The rate for Black and Scholes

In the log-moneyness ``k = \log(K / F)`` the price is

```math
C(\sigma, k) = e^{-rT} F \left( \Phi(d_1) - e^{k}\, \Phi(d_2) \right), \qquad d_{1,2} = \frac{-k}{\sigma\sqrt{T}} \pm \frac{\sigma\sqrt{T}}{2},
```

and the rate of convergence in ``\sigma`` can be read from the box.

!!! theorem "The rate in the volatility"
    On ``\sigma \in [a, b]``, ``0 < a < b``, the error of the interpolant of degree ``n`` in ``\sigma`` is ``O(\rho^{-n})`` for every ``\rho < \rho^*``, with

    ```math
    \rho^* = \frac{\sqrt b + \sqrt a}{\sqrt b - \sqrt a}.
    ```

!!! details "Proof"
    ``\Phi`` is entire, so for ``k \ne 0`` the only singularity of ``C(\cdot, k)`` in the complex plane is ``\sigma = 0``, where ``d_{1,2}`` have a pole. The map of ``[a, b]`` onto ``[-1, 1]`` takes it to ``x_0 = -(a + b) / (b - a)``. The ellipse
    ``E_\rho`` crosses the real axis at ``\pm (\rho + \rho^{-1}) / 2``, so it leaves ``x_0`` outside as long as

    ```math
    \rho < |x_0| + \sqrt{x_0^2 - 1} = \frac{a + b + 2 \sqrt{ab}}{b - a} = \frac{(\sqrt a + \sqrt b)^2}{(\sqrt b - \sqrt a)(\sqrt b + \sqrt a)} = \rho^* .
    ```

    For such a ``\rho`` the price is analytic on the closed ellipse and bounded there, and the previous theorem applies. For ``k = 0`` the price is entire in ``\sigma`` and the error falls faster still.

A lower volatility close to zero costs degrees: with ``b = 0.5``, ``\rho^*`` is 4.4 for ``a = 0.2`` and 1.9 for ``a = 0.05``. The proxy follows the rate. These are its largest errors against the closed form, with a degree in ``k`` high
enough not to matter:

```@eval
Main.DocumentationFigures.rate_table()
```

In ``k`` the price is entire, so the convergence is faster than any geometric rate, but from larger coefficients: 20 to 40 times those in ``\sigma`` at the same degree ([Accuracy and speed](performance.md)).

### The variables of the box

The box uses the log-moneyness, not the strike, and the smile near the money, where it varies most, sits in the middle of
the interval. The formula also shows that the market enters only through the factor ``e^{-rT} F = S_0 e^{-dT}``. The
same holds for every model whose log-return does not depend on the spot (the Lévy processes, Heston, the lognormal
mixtures and their shifted versions): ``C = S_0 e^{-dT}\, c(\theta, k)``. One interpolant of a maturity therefore serves
every spot, dividend and rate, by a ratio of these factors, and the derivatives with respect to them are exact
derivatives of the interpolant. Bachelier's model, whose increments do not scale with the spot, is the exception.

## Monte Carlo inner pricers

A Monte Carlo price is not a smooth function of the parameters unless the random numbers are the same at every node.

- **New random numbers at every node.** The price is the true price plus an independent error of standard deviation
  ``s`` at each node: white noise along the parameters. Its Chebyshev coefficients do not decay below about ``s``, and
  the interpolant oscillates between the nodes. In the prototype this proxy was 2 to 3 times *worse* than a single
  Monte Carlo price. `ChebyshevProxyMethod` refuses such a configuration (`reseed = false`).
- **The same random numbers at every node** (common random numbers, `reseed = true`). The price is then a smooth
  function of the parameters for every fixed set of paths, except where a path crosses a strike: each crossing adds a
  kink of size about ``1/N`` for ``N`` paths. The coefficients decay geometrically down to a floor of the order of
  the Monte Carlo error, then only algebraically. The proxy reproduces its inner pricer, Monte Carlo error included:
  an accurate inner pricer is worth its cost, since the fit pays it once.

The floor is why the degree stops on a **plateau**: when doubling the degree of a dimension reduces its trailing
coefficients by less than the factor `plateau`, the coefficients have reached the noise and more nodes would
interpolate noise. This is the chopping rule of Chebfun in spirit (Aurentz and Trefethen [3]): find where the
coefficients stop decaying, and cut there. The default tolerance is the inner Monte Carlo's standard error at the
center of the box.

## How the degrees are chosen

For each maturity, every dimension starts at `mindegree`. Repeatedly:

1. interpolate on the current grid (the nodes already priced are reused, the new ones priced);
2. for each dimension, take its trailing coefficients: the largest ``|c|`` over its last two degrees, over all the
   others and over calls and puts;
3. a dimension stops if they are below `tol`, if the last doubling reduced them by less than `plateau`, or at
   `maxdegree`; the others double.

The log-moneyness nodes cost nothing: one smile call at a parameter node prices every log-moneyness node, calls and puts
on the same paths. So the number of inner calls is ``\prod_{\text{parameters}} (n_i + 1)`` per round, whatever the
degree in ``k``. Calls and puts get one interpolant each: put–call parity holds exactly for the true prices, but not for
a Monte Carlo pricer, whose puts differ from calls minus the exact forward by the Monte Carlo error of the forward.

## Evaluation: the Clenshaw recurrence

A one-dimensional series ``\sum_{k=0}^{n} c_k T_k(x)`` is evaluated by Clenshaw's recurrence [4],

```math
b_{n+1} = b_{n+2} = 0, \qquad b_k = c_k + 2x\, b_{k+1} - b_{k+2}, \quad k = n, \dots, 1,
```

```math
p(x) = c_0 + x\, b_1 - b_2,
```

in ``O(n)`` operations, without computing the ``T_k``, and backward stable. A smile of many strikes at one parameter
point contracts the parameter dimensions once, leaving the coefficients of a one-dimensional series in ``k``, then runs
one recurrence per strike.

## Derivatives

The proxy is a polynomial, so its derivatives are exact derivatives of the polynomial. The derivative of a Chebyshev
series is again one, with coefficients from the backward recurrence

```math
c'_{n} = 0, \quad c'_{n-1} = 2n\, c_n, \qquad c'_{k-1} = c'_{k+1} + 2k\, c_k \quad (k = n-1, \dots, 1),
```

halving ``c'_0`` (`chebder`). By the same contour argument, the derivatives of the interpolant converge to those of
``f`` at a geometric rate too, lowered by a factor of order ``n`` per derivative: Greeks of a converged proxy are
accurate, a little less than prices.

In a calibration the proxy is differentiated in the model parameters by automatic differentiation: ForwardDiff
propagates dual numbers through the Clenshaw recurrence, Zygote uses the reverse rules of an evaluation
(`ChainRulesCore.rrule`, built from the derivative coefficients).

## Measuring the error in implied volatility

`tol` is a price tolerance. Calibrations work in implied volatility, and a price error ``\delta P`` becomes a volatility
error of about ``\delta P / \mathcal{V}``, ``\mathcal{V}`` the Black–Scholes vega. Where the vega is tiny (deep in the
money at low volatility) the implied volatility is ill-conditioned and any price error, even ``10^{-12}``, becomes
large in volatility. The fit therefore reports the volatility error on the validation points whose vega is at least
`vega_threshold`, and the price error everywhere.

## References

1. M. Gaß, K. Glau, M. Mahlstedt, M. Mair, *Chebyshev interpolation for parametric option pricing*, Finance and
   Stochastics 22, 701–731 (2018). [doi:10.1007/s00780-018-0361-y](https://doi.org/10.1007/s00780-018-0361-y)
2. L. N. Trefethen, *Approximation Theory and Approximation Practice*, extended edition, SIAM (2019), chapters 3, 7–8
   and 15.
3. J. L. Aurentz, L. N. Trefethen, *Chopping a Chebyshev series*, ACM Transactions on Mathematical Software 43(4),
   article 33 (2017).
4. C. W. Clenshaw, *A note on the summation of Chebyshev series*, Mathematical Tables and Other Aids to Computation 9,
   118–120 (1955).
