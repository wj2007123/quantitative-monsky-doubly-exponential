**[V3 manuscript and verification software · DOI 10.5281/zenodo.25324227](https://doi.org/10.5281/zenodo.25324227)** · [Download v3.0.0](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/releases/tag/v3.0.0)

# A doubly-exponential upper bound for the quantitative Monsky problem

[简体中文](README_zh.md) · [Manuscript (PDF)](paper/Monsky-A-v3-review.pdf) · [LaTeX](paper/Monsky-A-v3-review.tex) · [Audit notes](audit/README.md)

For a dissection of the unit square into an odd number $N$ of nondegenerate triangles, let $R$ be the largest area minus the smallest. We allow T-junctions. Write $\Delta(N)$ for the infimum of $R$. The manuscript gives two arguments with different constants.

| Argument | Initial radius | Next radius | Bound for odd $N\ge11$ |
|---|---|---|---|
| V3, Sections 1–5 | $1/560$ | $n^3e^2/75$ | $R < 2^{-1.10\,2^{N/4}}$ |
| Corrected interval argument, Appendix A | $1/501$ | $n^3e^2/45$ | $R < \exp(-0.6563\,2^{N/4})$ |

The first argument uses a four-triangle layer, a simultaneous fixed point and ordered dyadic rounding. Its proof is in the manuscript. The second uses interval arithmetic to propagate a differentiable graph. The two constructions share local geometry. A successful script run checks the computational claims, and mathematical review of the analytic steps remains essential.

Together with the [Labbé–Rote–Ziegler lower bound, Theorem 5.3](https://arxiv.org/abs/1708.02891v3), the stated upper bound gives $\log\log(1/\Delta(N))=\Theta(N)$ along odd integers. The optimal coefficient of $N$ in the double logarithm remains open.

## Reproduce the checks

Use Python 3.10 or later. From the repository root run

```sh
python -m pip install -r requirements.txt
python verify_review.py
```

The runner works in a temporary copy. It regenerates the two interval certificates, compares their JSON values to the stored results, runs the issue 1 regression tests and [five audit checks](audit/README.md), and cross-checks all 14 input records against the data in the paper. It also checks the inequalities printed in Appendix A and runs the manuscript tests.

| Command | What it checks |
|---|---|
| `python paper/check.py` | Standard-library rational checks on the V3 constants and all 11 distinct geometries for odd $N=11$ through 31. The first three records repeat the first three ladder examples. |
| `python paper/identities.py` | Symbolic area identities with SymPy. |
| `python paper/test_examples.py` | Rejections of invalid dissections, 15 examples through 39 and the dyadic [39-triangle certificate](paper/n39.json). |
| `python paper/construct.py 39` | Numerical parameter search followed by exact checking of the resulting rational example. Convergence is not assumed in the proof. |
| `python verify_all.py` | The corrected interval pipeline alone. Writes JSON certificates under `results/`. |
| `python audit/run.py` | Independent checks including exact clipping and the degree-ten example. |

Build the paper by running `pdflatex Monsky-A-v3-review.tex` twice inside `paper/`. TikZ draws both diagrams.

## Review and provenance

[Issue 1](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/issues/1) documented coefficient truncation and upward rounding in the original software. Chenxibenxi provided counterexamples, fixes and audit routines in [PR 2](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/pull/2). The original [v1.0.0 archive](https://doi.org/10.5281/zenodo.25292557) predates these fixes. Use the exact commit of the code you checked. [All software versions](https://doi.org/10.5281/zenodo.25292556).

The [interval implementation notes and historical search instructions](https://github.com/wj2007123/quantitative-monsky-doubly-exponential/blob/176ca1040680eb39b8acbd8e14e7f73600fa944f/README.md) are retained at the merge commit. Search tags and H/L patterns in old files describe approximate clusters. Finite examples only establish upper bounds. AI tools assisted with exploration, implementation, drafting and checks. Software is distributed under the [MIT license](LICENSE).
