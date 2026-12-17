**[V3 manuscript and verification software · DOI 10.5281/zenodo.25324227](https://doi.org/10.5281/zenodo.25324227)** · [Download v3.0.0](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/releases/tag/v3.0.0)

# Quantitative Monsky Problem: Doubly-Exponential Upper Bound and Certified Exact Rational Records ($n = 11\ldots 31$)

Previous archive (v1.0.0) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25292557.svg)](https://doi.org/10.5281/zenodo.25292557)

**English** | [简体中文](README_zh.md)

![Spiral 4-triangle shell mechanism and 90-degree cascade](results/figures/spiral_mechanism_schematic.png)

Computer-certified proof of a **doubly-exponential upper bound** for the **Quantitative Monsky Problem**, resolving the exact double-logarithmic asymptotic order of the minimal area range $\Delta(n)$ for dissections of the unit square $[0,1]^2$ into an odd number $n$ of triangles (allowing interior T-junctions):

$$\Delta(n) := \min_{D \in \mathcal{D}_n} \left(\max_{1 \le i \le n} a_i - \min_{1 \le i \le n} a_i\right).$$

---

## Main Theorem

**Theorem (Doubly-Exponential Upper Bound).** *For every odd integer $n \ge 11$, there exists a recursive spiral dissection (with a two-triangle strip when $n \equiv 1 \pmod 4$) of the unit square $[0,1]^2$ into $n$ nondegenerate triangles satisfying*

$$\Delta(n) \le \exp\!\bigl(-c \cdot 2^{n/4}\bigr) = 2^{-\Omega(2^{n/4})},$$

*with explicitly certified constants $c = 0.9281$ for all $n \equiv 3 \pmod{4}$ ($n \ge 11$) and $c = 0.6563$ (also implying $\Delta(n) \le 2^{-0.9468 \cdot 2^{n/4}}$) for all odd $n \ge 11$.*

Combined with the real-algebraic-geometry doubly-exponential lower bound $\Delta(n) \ge 1/2^{O(9^n n^2)} = 2^{-2^{O(n)}}$ of Labbé, Rote, and Ziegler (*Experimental Mathematics* 29(3), 2020; [arXiv:1708.02891](https://arxiv.org/abs/1708.02891)), this closes the gap between their superpolynomial upper bound $2^{-\Omega(\log^2 n)}$ and doubly-exponential lower bound, pinning down the exact double-logarithmic order:

$$\log\log\!\left(\frac{1}{\Delta(n)}\right) = \Theta(n).$$

In particular, a **single** recursive combinatorial spiral family breaks past the single-exponential $2^{-\Theta(n)}$ heuristic discussed in Labbé–Rote–Ziegler (Section 7.6, *"A heuristic argument for an exponential decrease"*).

![Doubly-exponential area-range decay vs LRZ 2020 and exponential heuristic](results/figures/doubly_exponential_scaling.png)

---

## Proof Architecture (100% Zero-Floating-Point-Trust Certified)

The proof closes cleanly in three lemmas plus elementary monotonicity:

1. **Lemma 1 — Exact 4-Triangle Quadratic-Tilt Shell Identity (`src/verify_shell_identity.py`):**
   On the canonical quadrilateral $Q(\alpha,\beta) = \mathrm{conv}\{(0,0),(1,0),(1+\alpha,1+\beta),(0,1)\}$, setting
   $$\beta = -\frac{\alpha^2}{2+\alpha}, \qquad L_1 = \left(0, \frac{1+\alpha}{2+\alpha}\right), \qquad R_1 = \frac{Q+T}{2}$$
   yields 4 triangles $(P,Q,L_1),(Q,R_1,L_1),(R_1,T,L_1),(L_1,T,S)$ of **identically equal area** $\frac{1+\alpha}{2(2+\alpha)}$, squaring a horizontal shear $\alpha$ into a perpendicular vertical tilt $\beta = O(\alpha^2)$. At the final rectangular closing stage ($\beta = 0$), setting $y_L = \frac{1+\alpha}{2+\alpha}$ places the mean area $A_{\mathrm{tot}}/4$ exactly at the midpoint of $[A_1, A_2]$ with normalized range $\frac{\alpha^2}{2(2+\alpha)^2} \sim \frac{\alpha^2}{8}$.
2. **Lemma 2 — Uniform Non-Asymptotic $n \mapsto n+4$ Contraction for ALL $n \ge 7$ (`src/prove_lemma2_nonasymptotic.py`):**
   Gluing the 4-triangle shell along $EF$ while extending $SF$ collinearly, starting from an inner equal-area $n$-dissection curve $\alpha = f_n(\beta)$ and rescaling horizontally before applying the diagonal reflection $(x,y) \mapsto (y,x)$ produces the coupled area-matching and shell-closure system. Compactifying all $n \ge 7$ via $\tau = 1/n \in [0, 1/7]$ and $\eta = n^3 \varepsilon_n \in [0, 7/10]$, **pure `fractions.Fraction` interval arithmetic** proves uniformly for every $n \ge 7$:
   - Unique $C^1$ solution via 1D IVT + strictly positive Jacobian determinant $\det J \ge 1.06 \times 10^7 > 0$;
   - Amplitude contraction $\varepsilon_{n+4} = \frac{n^3}{45}\varepsilon_n^2$ (`|alpha_next|/eps_{n+4} <= 0.9535 < 1`), inner domain containment (`|beta|/eps_n <= 0.0094 < 1`), and $\eta_{n+4} < 0.043 < 7/10$;
   - Slope preservation $|f'_{n+4}| \le 0.03144 < 1/2$, geometric positivity $y_L \in [0.470, 0.531] \subset (0,1)$, and strict half-plane separation across the gluing segment $EF$;
   - Final unit-square closing stage bound $R(n+4) \le \frac{n}{30}\varepsilon_n^2 < \frac{n}{16}\varepsilon_n^2$ for all $n \ge 7$.
3. **Lemma 3 — Exact Rational Interval Base Case at $n_0 = 7$ & Tail Sum (`src/certify_doubly_exponential_theorem.py`):**
   Pure `Fraction` interval arithmetic on the exact degree-6 bivariate closure polynomial $\Psi_7^+(\alpha,\beta)=0$ of the 7-triangle $(+,-,+,-,-,+)$ dissection over $[-1/501, 1/501]^2$ certifies $|f_7(\beta)| \le 1/501$, $|f'_7(\beta)| \le 0.1631 < 1/4$, and all geometric positivity inequalities. Combining with the elementary strip monotonicity $\Delta(n+2) \le \frac{n}{n+2}\Delta(n)$ yields $\Delta(n) \le \exp(-0.6563 \cdot 2^{n/4})$ for all odd $n \ge 11$.

---

## Certified constructions ($n = 11 \ldots 31$)

The standalone verifier checks 14 rational entries representing 11 distinct dissections. The three champion files repeat the first three ladder geometries. It checks containment, positive areas, exact area sum and pairwise separation. The additional runner-up and algebraic example are checked by [the audit scripts](audit/README.md). H/L labels describe approximate clusters in the rational examples. The comparison column cites selected reference values, without claiming global optimality or priority.

| $n$ | Published comparison | **Range $R$ (approx.)** | Ratio to comparison | Construction / Seed | Certificate |
|---:|---|---:|---:|---|---|
| **11** | Mansow (2003) `1212221`: `4.152e-6` | **`5.682252481211e-8`** | **$73.1\times$** | Primitive $N=11, B=6, t=3, j=2$ ($6H+5L$) | `CHAMPION_n11_CERTIFIED.json` |
| **11** *(2nd)* | same | **`1.279826881267e-7`** | **$32.4\times$** | Primitive $N=11, B=7, t=2, j=2$ (seed for $n=15..31$) | `RUNNERUP_n11_CERTIFIED.json` |
| **11** *(alg.)* | same | **`3.594190610613e-7`** | **$11.55\times$** | `7_pmpmmp + 4R`, irreducible deg-10 $\mathbb{Q}(r_*)$ cert | `EXACT_ALGEBRAIC_CERTIFICATE_n11_7plus4.json` |
| **13** | Inherited Mansow: `3.513e-6` | **`3.595180915976e-9`** | **$977.1\times$** | $n=9$ primitive B + 4-tri shell ($6H+7L$) | `CHAMPION_n13_CERTIFIED.json` |
| **15** | LRZ (2020) Table 2: `1.0574e-6` | **`7.939526194177e-12`** | **$1.33 \times 10^5\times$** | $n=11$ runner-up + 4-tri shell (T) | `CHAMPION_n15_CERTIFIED.json` |
| **17** | LRZ (2020) Table 2: `6.942e-8` | **`7.186796874761e-15`** | **$9.66 \times 10^6\times$** | Spiral ladder (LB) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **19** | LRZ (2020) Table 2: `8.410e-8` | **`7.383125472265e-20`** | **$1.14 \times 10^{12}\times$** | Spiral ladder (TL) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **21** | LRZ (2020) Table 2: `1.116e-8` | **`1.159523459117e-25`** | **$9.62 \times 10^{16}\times$** | Spiral ladder (LBR) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **23** | LRZ (2020) Table 2: `7.072e-9` | **`2.177731471392e-35`** | **$3.25 \times 10^{26}\times$** | Spiral ladder (TLB) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **25** | LRZ (2020) Table 2: `1.491e-9` | **`9.008757112264e-47`** | **$1.66 \times 10^{37}\times$** | Spiral ladder (LBRT) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **27** | LRZ (2020) Table 2: `2.532e-10` | **`5.078575879614e-66`** | **$4.99 \times 10^{55}\times$** | Spiral ladder (TLBR) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **29** | LRZ (2020) Table 2: `1.805e-11` | **`1.334448595833e-88`** | **$1.35 \times 10^{77}\times$** | Spiral ladder (LBRTL) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |
| **31** | LRZ (2020) Table 2: `4.892e-12` | **`6.295566583639e-127`** | **$7.77 \times 10^{114}\times$** | Spiral ladder (TLBRT, 465 SAT pairs) | `DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json` |

*(For $n = 9$, see the companion repository [`quantitative-monsky-n9`](https://github.com/wj2007123/quantitative-monsky-n9), DOI [`10.5281/zenodo.25288391`](https://doi.org/10.5281/zenodo.25288391), certifying $\Delta(9) \le 7.2600559 \times 10^{-6}$, a $17.54\times$ improvement over [arXiv:2609.22693](https://arxiv.org/abs/2609.22693).)*

---

## Instant Independent Verification

### Option 1: Zero-Dependency Python Stdlib Verifier (< 1 second)
Requires **only** Python 3's built-in `fractions.Fraction` (no third-party packages):
```bash
python verify_records_standalone.py
```
Verifies all 14 exact rational certificates ($n = 11, 13, 15$ champions + full $n = 11 \ldots 31$ ladder down to $6.2956 \times 10^{-127}$).

### Option 2: Complete 5-Stage Zero-Floating-Point-Trust Proof Suite (~10 seconds)
```bash
pip install -r requirements.txt
python verify_all.py
```
Runs all five independent certification stages:
1. **Stage 1 (`tests/test_verifier.py`)**: 9/9 adversarial cheat-detection tests (catching $10^{-30}$ overlap+gap cheats, duplicates, out-of-bounds vertices, degenerate triangles, gaps).
2. **Stage 2 (`verify_records_standalone.py`)**: Exact `Fraction` verification of all 14 rational certificates up to $n = 31$.
3. **Stage 3 (`src/verify_shell_identity.py`)**: Exact SymPy certification of Lemma 1 (4-triangle shell identity, final closing stage, and zero-kink collinear gluing).
4. **Stage 4 (`src/prove_lemma2_nonasymptotic.py`)**: Exact `Fraction` interval proof of Lemma 2 uniformly for ALL integers $n \ge 7$ (compactified box $\tau = 1/n \in [0, 1/7]$, $\eta = n^3\varepsilon_n \in [0, 7/10]$) and the non-asymptotic unit-square closing stage.
5. **Stage 5 (`src/certify_doubly_exponential_theorem.py`)**: Exact `Fraction` interval certification of Lemma 3 ($n_0 = 7$ base case) and explicit asymptotic constants $c = 0.9281$ ($n \equiv 3 \pmod 4$) and $c = 0.6563$ (all odd $n \ge 11$).

### Cross-checks for the proof and examples

Run `python audit/run.py` and `python -m unittest discover -s tests -p test_certification.py` from the repository root. [Audit notes](audit/README.md) explain the independent checks, the choice of radius $1/501$, the rational certificate format and how to reproduce the earlier rounding issue.

### Optional: Compiling the C++17 $n = 11$ Topology Search Engine
The $n = 11$ champions were discovered by screening **24,779,009** unique topologies across all five layers $N \in \{9, 10, 11, 12, 13\}$ (`src/cpp/search_n11.cpp`):
```bash
g++ -O3 -march=native -std=c++17 -pthread src/cpp/search_n11.cpp -o src/cpp/search_n11
```

---

## Repository Structure

```text
├── verify_records_standalone.py              # Zero-dependency exact Fraction verifier (< 1 s, 14 certs)
├── verify_all.py                             # 5-stage full zero-floating-point-trust certification suite
├── requirements.txt
├── CITATION.cff / .zenodo.json / LICENSE
├── tests/
│   └── test_verifier.py                      # 9 adversarial cheat-detection unit tests
├── src/
│   ├── verifier.py / topology.py / minimax.py
│   ├── verify_shell_identity.py              # Stage 3: Lemma 1 exact SymPy certification
│   ├── prove_lemma2_nonasymptotic.py         # Stage 4: Lemma 2 exact Fraction proof (all n >= 7)
│   ├── prove_base_case_n7_exact.py           # Exact derivation of Psi_7^+(alpha, beta) = 0
│   ├── certify_doubly_exponential_theorem.py # Stage 5: Lemma 3 base case & explicit constants
│   ├── certify_algebraic_7plus4.py           # Search prototype. For verification use audit/algebraic.py
│   ├── check_higher_shells.py                # Optimality of m=4 among 2^k-triangle shells
│   ├── build_certified_ladder.py             # Constructive n=11..31 spiral ladder builder
│   ├── plot_champions_and_scaling.py / generate_all_figures.py
│   └── cpp/search_n11.cpp                    # Multithreaded C++17 exhaustive & evolutionary searcher
└── results/
    ├── CHAMPION_n11_CERTIFIED.json / RUNNERUP_n11_CERTIFIED.json
    ├── CHAMPION_n13_CERTIFIED.json / CHAMPION_n15_CERTIFIED.json
    ├── EXACT_ALGEBRAIC_CERTIFICATE_n11_7plus4.json
    ├── DOUBLY_EXPONENTIAL_LADDER_CERTIFIED.json
    ├── LEMMA2_NONASYMPTOTIC_CERT.json
    ├── DOUBLY_EXPONENTIAL_THEOREM_CERT.json
    ├── cpp11_*.jsonl                         # Curated C++17 top-hit logs across N=9..13
    └── figures/                              # Publication-ready PNG & SVG figures
```

---

## Acknowledgments & AI Tool Disclosure

AI coding and mathematical-reasoning assistants were used during the exploration, search-engine implementation, symbolic/interval certification scripting, and documentation drafting. All mathematical proofs, symbolic identities, non-asymptotic interval bounds, and exact rational certificates in this repository are deterministically verified with zero floating-point trust by the included self-contained verification scripts and reviewed by the author, who takes full responsibility for all claims.

---

## References

- P. Monsky (1970), *On Dividing a Square Into Triangles*, Amer. Math. Monthly 77(2), 161–164.
- K. Mansow (2003), *Ungerade Triangulierungen eines Quadrats von kleiner Diskrepanz*, Diplomarbeit, TU Berlin.
- B. Schulze (2011), *On the area discrepancy of triangulations of squares and trapezoids*, Electron. J. Combin. 18(1), Paper 137, 16 pp.
- J.-P. Labbé, G. Rote, G. M. Ziegler (2020), *Area Difference Bounds for Dissections of a Square into an Odd Number of Triangles*, Experimental Mathematics 29(3), 253–275 ([arXiv:1708.02891](https://arxiv.org/abs/1708.02891)).
- M. Li (2026), *Exact Area-Range Minima in the Quantitative Monsky Problem for Five and Seven Triangles*, [arXiv:2609.22693](https://arxiv.org/abs/2609.22693).
- W. Ji (2026), *Quantitative Monsky Problem ($n = 9$): Certified $17.54\times$ Improved Upper Bound and Exact Fixed-Topology Minimax Proof*, Zenodo, [10.5281/zenodo.25288391](https://doi.org/10.5281/zenodo.25288391).

---

## Citation

If you use this software, proof artifacts, or exact rational certificates in your research, please cite it as:

```bibtex
@software{ji_2026_monsky_doubly_exponential,
  author       = {Ji, Wangkailai},
  title        = {{Quantitative Monsky Problem: Doubly-Exponential Upper Bound Delta(n) <= exp(-c * 2^(n/4)) and Certified Exact Rational Records for n = 11..31}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25292557},
  url          = {https://doi.org/10.5281/zenodo.25292557}
}
```

---

## License

Released under the [MIT License](LICENSE).
