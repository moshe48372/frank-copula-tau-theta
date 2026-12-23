# An explicit formula for the Frank copula parameter from Kendall's tau
**DOI:** [10.5281/zenodo.25583682](https://zenodo.org/records/25583682)

For the bivariate Frank copula, Kendall's tau is
$\tau(\theta) = 1 - \frac{4}{\theta}(1 - D_1(\theta))$ with $D_1$ the
first Debye function. Unlike Clayton and Gumbel, this has no closed-form
inverse, and standard software root-finds on the Debye integral.

This repository gives an explicit rational formula

$$\hat\theta(\tau) = \operatorname{sign}(\tau)\,\frac{9|\tau|}{1-|\tau|}\,R(|\tau|),
\qquad
R(t) = \frac{1 + \sum_{j=1}^6 a_j t^j}{1 + \sum_{j=1}^6 b_j t^j}$$

with coefficients fitted by minimax relative error subject to exact
asymptotic constraints at both $\tau \to 0$ ($\theta \sim 9\tau$) and
$\tau \to 1$ ($\theta \sim 4/(1-\tau)$).

**Accuracy:** maximum relative error $1.20\times10^{-7}$ over
$\tau \in (-1,1)$ (dense grid), interval-arithmetic bound
$1.25\times10^{-7}$ on $\theta \in [0.01, 10^4]$ with analytic tails
below $10^{-9}$. Degree-5 and degree-4 variants: $1.21\times10^{-6}$
and $3.10\times10^{-5}$. One Newton step from the formula reaches
$4\times10^{-13}$.

**Speed:** about 6 ns per evaluation in C (about 1 ns in float32),
branch-free apart from the sign; formula + one Newton step is roughly
50x faster than root-finding to the same accuracy.

## Contents

- `manuscript.md` — the paper.
- `reproduce.py` — self-contained verification (NumPy only):
  `python3 reproduce.py`
- `bench.c` — C benchmark: `gcc -O3 -march=native -o bench bench.c -lm && ./bench`

## Python usage

```python
def frank_theta(tau):
    a = [-2.649317936182, 2.138698230576, 0.754406924282,
         -2.118187901964, 1.215609274651, -0.135418091774]
    b = [-1.649317936182, -0.320619705607, 2.580288962152,
         -1.475389574027, -0.294655628559, 0.622722506298]
    t = abs(tau)
    num = den = 1.0
    tp = 1.0
    for aj, bj in zip(a, b):
        tp *= t
        num += aj * tp
        den += bj * tp
    v = 9.0 * t / (1.0 - t) * num / den
    return v if tau >= 0 else -v
```

Use coefficients at 10 or more decimal places; rounding to 6 places
degrades the maximum error to about $1.1\times10^{-6}$.

## AI disclosure

This work was produced with substantial assistance from an AI system
(Muse, by Meta), which carried out the literature search, fitting,
verification, benchmarking, and drafting under the author's direction.
The author is responsible for the final content.

## License

CC BY 4.0.
