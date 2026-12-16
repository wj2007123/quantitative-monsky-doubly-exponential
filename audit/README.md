# Reproducing the checks in issue #1

Run from the repository root with the usual dependencies and assertions enabled.

```sh
python verify_records_standalone.py
python verify_all.py
python -m unittest discover -s tests -p test_certification.py
python audit/run.py
```

The first two commands use the main verification path. The last command runs each script below in a fresh process and leaves the certificate files unchanged. Each script can also run separately, e.g. `python audit/step.py`. No optimizer, topology search or network access is required.

| Script | What it checks |
| --- | --- |
| `geometry.py` | Solve affine constraints simultaneously over the rationals. Compute shoelace areas and clip each triangle against the other triangle's three half-planes. Check 2,768 pairs in the 14 default entries and 55 more for the runner-up. |
| `base.py` | Cross-multiply the rail closure relation. Bound all nonlinear terms of the degree-six factor and its derivatives by absolute coefficient sums at both radii. |
| `step.py` | Evaluate the scaled geometric equations directly with rational intervals and forward differentiation. |
| `constants.py` | Enclose the infinite sum with 40 terms, rational logarithm bounds and an analytic tail. Compare the constants for both radii by fourth powers. |
| `algebraic.py` | Reconstruct the extra 11-triangle example from its H/L word, polynomial and isolating interval. Check the exact areas, geometry and range in the specified number field. |

The first four scripts import no project code. The algebraic reconstruction reuses `src.verifier` for the number field and geometry checks. It bypasses the missing optimizer helper in the historical generator `src/certify_algebraic_7plus4.py`. It checks the supplied example without rerunning its discovery.

## Why the interval checks changed

Converting a SymPy rational with `int(c)` drops its fractional part. The main proof now preserves the numerator and denominator and checks both points from [issue #1](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/issues/1) by direct substitution. Reverting the coefficient conversion makes the face check fail.

The independent calculation divides the area error by $4\tau$ and the shell closure by $\tau^4\eta^2$ for positive parameters, then evaluates the simplified expressions on the closed box. The two functions are called $G,H$ in `step.py`. Their normalization differs from the main proof, so the numerical determinant bounds differ too.

Fix the next input $g$. The opposite signs on the two $d$ faces and $G_d>0$ give a unique $d=\Phi(B,g)$. Along that graph the derivative of $H$ with respect to $B$ is $\det J/G_d>0$. Its opposite signs on the two $B$ faces then give the unique solution in the box. The implicit function theorem and uniqueness glue the local branches. The derivatives include the dependence of the inner tilt on $B$. The normalized input and output have the same scale, so the derivative of the normalized output with respect to $g$ bounds the new slope.

## Why the base radius changed

Let $n_k=7+4k$ and $L_k=-\ln\varepsilon_{n_k}$. Unrolling the recurrence gives

$$
L_k/2^k \ge A = \ln(1/\varepsilon_7)
- \sum_{j\ge0}2^{-j-1}\ln((7+4j)^3/45).
$$

Every subtracted term is positive. Closing gives $R(n_k+4)<\varepsilon_{n_{k+1}}$. The resulting coefficient is $A/2^{7/4}$ for $n\equiv3\pmod4$. Extending by two triangles multiplies the range by $n/(n+2)$, giving the uniform coefficient $A/2^{9/4}$.

| Radius | Enclosure of the uniform coefficient |
| --- | --- |
| $1/500$ | $(0.656277844490, 0.656277844494)$ |
| $1/501$ | $(0.656697872809, 0.656697872813)$ |

The first interval cannot justify rounding up to 0.6563. Rechecking **both** faces of the smaller box proves the required value containment. The new radius supports the published 0.6563 with room to spare.

Both implementations reduce logarithms to $1\le x\le 2$. For $z=(x-1)/(x+1)$, the first $m$ terms of $2\sum_{j\ge0} z^{2j+1}/(2j+1)$ give a lower bound with remainder at most $2z^{2m+1}/((2m+1)(1-z^2))$. The main proof takes 12 terms and bounds the outer tail from index 24 by $25/2^{24}$. The audit uses 18 terms and the sharper tail from index 40, at most $41\ln(2)/2^{41}$.

## Certificate format

The two regenerated proof JSON files store rational bounds and guaranteed decimal constants as strings. Read them with `fractions.Fraction`. The theorem certificate replaces the old rounded sample table with a lower bound on $L_k/2^k$ valid for every $k$. The rational dissection files are unchanged. A successful audit establishes feasible upper bounds and does not establish optimality.
