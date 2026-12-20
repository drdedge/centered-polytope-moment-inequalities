# Sharp Facet-to-Volume Moment Inequalities and Covariance Bounds for Centered Convex Polytopes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25050469.svg)](https://doi.org/10.5281/zenodo.25050469)

**Author:** David S. Edgeley, Independent Researcher<br>
[ORCID](https://orcid.org/0009-0005-9120-0802) · [Google Scholar](https://scholar.google.com/citations?user=j99-vIsAAAAJ&hl=en) · [GitHub](https://github.com/drdedge)<br>
**Zenodo concept DOI (all versions):** [10.5281/zenodo.25050469](https://doi.org/10.5281/zenodo.25050469)
**License:** [CC-BY-4.0](LICENSE)

GitHub release notes and versioned source archives are on the [Releases page](https://github.com/drdedge/centered-polytope-moment-inequalities/releases).

---

## Overview

This repository contains the manuscript, compiled PDF, pure Python standard-library exact rational verifier, exact rational witnesses, optimality sequence checks, and centered-wall subclass supplement for:

> **Sharp Facet-to-Volume Moment Inequalities and Covariance Bounds for Centered Convex Polytopes**

### Summary of Proved Results

- **Facet-to-volume localization walls (full 3D generality):**
  Centered square frustums attain the sharp constants. The displayed rational upper bounds are slightly larger.
  - First-moment cap: $\mu_{hk} \le \frac{10}{27}$ (`P_\mu` exact 3-chart Möbius positivity; 1D supremum $\approx 0.369930192234$)
  - Signed-square wall (`A1`): $3 H_k \mathbb{E}_{F_k}[b^2] \le \frac{52}{25}\,\mathbb{E}_P[b^2]$ (`4`-chart Möbius positivity; 1D supremum $\approx 2.076931944013$)
  - Nonnegative-product wall (`A4a`): $3 H_k \mathbb{E}_{F_k}[g_1 g_2] \le \frac{193}{125}\,\mathbb{E}_P[g_1 g_2]$ (`6`-chart Möbius positivity; 1D supremum $\approx 1.542930101091$)
- **Facet mass vs. slack variance (`A3` & `T9` cuts, full 3D via frustum comparison):**
  - $2H_h \le \operatorname{Var}_P(s_h)$ (`A3`, exact at prism bases), sharp cone-tangent cut $2\Sigma_U^{(h)} - 8H_h + 1 \ge 0$, and the nonredundant `T9` linear envelope (`5/5` LP non-redundancy verified)
  - Sharp 1D centered wall $\le \frac{3}{2}$, plus five proved 3D subclasses in Proposition 2.5 and [`centered-wall/CENTERED_WALL_SUBCLASSES.md`](centered-wall/CENTERED_WALL_SUBCLASSES.md): deep bodies ($m/L \le \frac{3}{10}$), centroid-reflected facets (including all centrally symmetric convex bodies), homothetic slices with affine centroid path (**sharp transverse bound $\frac{5}{4}$** attained at cones, full wall $\le \frac{3}{2}$), two-width independent tapers / prismatoids, and base-centroid-vanishing tests under arbitrary centroid paths
- **Second facet-moment upper envelopes (`D4-Global+` & `D4-GE+`):** Exact 2D convex-perspective envelopes for $U_{hk}$ (global and $3\mu \le 8H$)
- **1D log-concave & cut-isoperimetric bounds:** `T2` ($\frac{4}{3}$, all-$n$ Taylor certificate), `T3` ($\frac{1}{4}$, Fradelizi), product ($\frac{2}{3}$), and box ($4\mathbb{E}[f_1 f_2] \ge \mathbb{E}[f_1^2] + \mathbb{E}[f_2^2]$)
- **Transition identity & normal-inertia bounds:**
  - $S^2 + S = 12 H \mathbf{1}^T$ and full/arbitrary-subset cone inequalities (`T6`)
  - Polytope Schur LMI (`T10`, $\frac{1}{15}\Sigma_P^{-1} \preceq M_H$) and $Z$-energy bound (`T8` $\le 9$) with an explicit integer-vertex $(V=24, F=23)$ witness ([`witness_t8_24_23.json`](witness_t8_24_23.json)) achieving $4.4302876006637466\ldots$ both unrestricted and under cross-product restriction (pinning $C_{T8} \in [4.4302876006637466, 9]$), plus an irregular triangulated $(V=19, F=34)$ control ([`witness_t8_19_34.json`](witness_t8_19_34.json))
- **Sharp primal vertex-cone bounds:**
  - Exact apex-re-coning matrix identity $20\Sigma_P - 4 M^{(V)} = \sum_{i,t} W_i w_t(v_i)(v_i + s_t)(v_i + s_t)^T \succeq 0$ proving the **completely sharp sandwich** $\frac{1}{5} M^{(V)} \preceq \Sigma_P \preceq \frac{3}{5} M^{(V)}$ (with whole-matrix lower equality precisely for tetrahedra, extending to $\Sigma_P \succeq \frac{1}{d+2}M^{(V)}$ in $\mathbb{R}^d$ sharp on $d$-simplices), the optimal vertex bound $v_h v_h^T \preceq 9 M^{(V)}$ (both upper constants $\frac{3}{5}$ and $9$ proved optimal via an explicit layered family), `V1` ($W_k \le \frac{1}{4}$), and `P6/V7` ($\ge \frac{9}{64}$)

---

## Repository Contents

| Path | Purpose |
| --- | --- |
| [`paper_b_moment_inequalities.pdf`](paper_b_moment_inequalities.pdf) | Compiled `amsart` manuscript PDF |
| [`paper_b_moment_inequalities.tex`](paper_b_moment_inequalities.tex) | LaTeX manuscript source |
| [`references.bib`](references.bib) | Primary-source-verified BibTeX bibliography (46 cited entries) |
| [`paper_b_moment_inequalities.bbl`](paper_b_moment_inequalities.bbl) | Generated `amsplain` bibliography for reproducible TeX / arXiv builds |
| [`verify_paper_b.py`](verify_paper_b.py) | Pure Python 3.12+ stdlib exact rational verifier (zero NumPy/SciPy/BLAS; Bareiss PSD checks, Möbius charts, optima brackets, `(24,23)` exhaustive cross-product witness, `(19,34)` irregular control, 12 controls + boxed primal identity, and `n=4,8,16,32` optimality sequence) |
| [`witness_t8_24_23.json`](witness_t8_24_23.json) | Exact integer-vertex $(V=24, F=23)$ polytope witness for `T8` ($4.4302876006637466\ldots$) |
| [`witness_t8_19_34.json`](witness_t8_19_34.json) | Exact rational $(V=19, F=34)$ irregular triangulated control for `T8` ($4.2773241242500035\ldots$) |
| [`REPLAY_PAPER_B.txt`](REPLAY_PAPER_B.txt) | Reference exact verification output log |
| [`centered-wall/CENTERED_WALL_SUBCLASSES.md`](centered-wall/CENTERED_WALL_SUBCLASSES.md) | Proved 3D subclasses for the centered facet wall ($\le \frac{3}{2}$, sharp $\frac{5}{4}$ homothetic transverse bound) and open 2D fiber reduction |
| [`centered-wall/verify_centered_wall_subclasses.py`](centered-wall/verify_centered_wall_subclasses.py) | Exact rational verifier for prismatoid, frustum, 1,600 nonlinear taper pairs, and homothetic comparison profiles |
| [`SHA256SUMS.txt`](SHA256SUMS.txt) | SHA-256 digests for all manuscript, witness, replay, and verifier files |
| [`.zenodo.json`](.zenodo.json) / [`CITATION.cff`](CITATION.cff) | Zenodo release and citation metadata |

---

## Reproducibility & Verification

All verification scripts use **only the Python standard library** (`fractions`, `hashlib`, `itertools`, `json`, `math`, `pathlib`, `sys`, `time`) with **zero external packages** and fraction-free Bareiss positive semidefiniteness checks.

From the repository root (Python 3.12+):

```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IBS verify_paper_b.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IBS centered-wall/verify_centered_wall_subclasses.py
```

To rebuild the PDF from source:

```sh
pdflatex -interaction=nonstopmode paper_b_moment_inequalities.tex
bibtex paper_b_moment_inequalities
pdflatex -interaction=nonstopmode paper_b_moment_inequalities.tex
pdflatex -interaction=nonstopmode paper_b_moment_inequalities.tex
```

---

## Author Contributions & AI Disclosure

- **David S. Edgeley (Author):** Conceived the research direction, defined the standalone convex-geometry scope of this manuscript, designed and orchestrated the multi-agent discovery and adversarial-review workflow across heterogeneous AI systems, curated and critically refined which proposed arguments, witnesses, and citation repairs to adopt, certify in exact arithmetic, or record as open problems, and directed the reproducibility and archival standards of the release.

Generative AI tools contributed substantively under the author's direction:

- **Gemini 4 Neon** (used through Antigravity) generated the initial manuscript draft, proposed mathematical arguments, and wrote the exact rational verification code.
- **OpenAI Codex** subsequently performed an independent automated pre-submission review of the proof steps, computations, reproducibility package, and bibliographic references, and proposed the sharp primal vertex-inertia lower-bound identity and optimality sequence (`Theorems 2.11(3)` and `2.12`), the stronger `(V=24, F=23)` `T8` witness (`Theorem 2.10(3)`), and the sharper `5/4` homothetic transverse centered-wall bound (`Proposition 2.5(c)`).

All incorporated results in this repository have been verified in exact rational arithmetic using the standalone Python standard-library scripts above (`verify_paper_b.py` and `centered-wall/verify_centered_wall_subclasses.py`). The listed author takes full responsibility for the contents of the manuscript and archive.


## Website publication

See [publication preparation and automatic release assets](publication/README.md) for the release checklist and read-only rehearsal.
