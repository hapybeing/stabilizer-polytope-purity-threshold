# A Universal Spectral Bound on Dual Stabilizer Polytopes and an Improved Purity Threshold for Multiqubit Magic

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24842285.svg)](https://doi.org/10.5281/zenodo.24842285)

**Author:** Gaurang Kumar  
**Zenodo Preprint:** Concept DOI [`10.5281/zenodo.24842285`](https://doi.org/10.5281/zenodo.24842285) (v1.0.0: [`10.5281/zenodo.24842286`](https://doi.org/10.5281/zenodo.24842286))  
**Target Problem:** [Open Quantum Problem E29](https://openquantumproblems.com/sharp) / [QIQCOP Zoo `op_6d9a72b32070a900`](https://qiqc-op.com/problem/op_6d9a72b32070a900/) (Hilbert–Schmidt inradius and purity threshold of the multiqubit stabilizer polytope)

## Overview

For an $n$-qubit system ($d = 2^n$), let $\mathrm{STAB}_n$ denote the stabilizer polytope and
$$\Lambda_n := \left\{ A = A^\dagger : \operatorname{Tr}(A) = 1,\; \operatorname{Tr}(A\sigma) \ge 0 \;\;\forall \sigma \in \mathcal{S}_n \right\}$$
its trace-one dual polytope, with $Q_d := \max_{A \in \Lambda_n} \operatorname{Tr}(A^2)$. By polar duality, every $n$-qubit density operator $\rho$ satisfying $\operatorname{Tr}(\rho^2) \le \frac{1}{d - 1/Q_d}$ lies inside $\mathrm{STAB}_n$ (magic-free).

Building on the Pauli-compression framework of Liu and Liu ([arXiv:2609.03944v2](https://arxiv.org/html/2609.03944v2), Sept. 2026), we establish:

1. **Universal Telescoping Spectral Bound (Theorem 2):** For every $n \ge 2$ ($d = 2^n$) and every $A \in \Lambda_n$,
   $$\lambda_{\max}(A) \le 1 + \frac{2(\sqrt{3} - 1)}{3}\left(1 - \frac{1}{d}\right) < \frac{1 + 2\sqrt{3}}{3} \approx 1.488034.$$
2. **Sharp Capped Third-Moment Inequality (Theorem 3):** Exact closed-form upper bound $T_d^{\mathrm{cap}}(q, L)$ on $\operatorname{Tr}(A^3)$ subject to $\operatorname{Tr}(A) = 1$, $\operatorname{Tr}(A^2) = q$, and $\lambda_{\max}(A) \le L$.
3. **Improved Universal Purity Threshold (Theorem 4):** Certified in exact rational arithmetic (`fractions.Fraction`) from $d = 8$ to $d = 2^{24}$ plus an analytical infinite-tail proof:
   - $Q_8 \le 2.0805997151$ (improving $67/32 = 2.093750$),
   - $Q_d < \frac{433717}{200000} = 2.168585$ for all $n \ge 1$ (improving $2.181847$),
   - Guaranteed magic-free purity threshold $\operatorname{Tr}(\rho^2) \le \frac{1}{d - a_\ast}$ with **$a_\ast = \frac{200000}{433717} \approx 0.46113018$** (improving $a_\ast = 0.45832734$ for every $n \ge 3$).

## Reproducible Verification

Run the standalone exact-rational verification script (requires only Python 3 and NumPy):

```bash
python3 verify_purity_threshold.py
```

The script independently checks:
- All 8 Clifford-inequivalent vertex orbits of $\Lambda_2$ (22,320 vertices) against all 60 two-qubit stabilizer states, certifying $Q_4 = 2$ and $L_4 = (1+\sqrt{3})/2$.
- Every rational certification step from $d = 8$ through $d = 2^{24}$ using `fractions.Fraction`.
- The exact rational infinite-tail inequality certifying $Q_d < 433717/200000$ for all $d = 2^n$.

## Repository Contents

- `stabilizer_polytope_purity_threshold.tex` — Complete self-contained LaTeX manuscript (compiles with `lualatex` or `pdflatex`).
- `verify_purity_threshold.py` — Standalone exact-rational verification certificate.
- `.github/workflows/verify.yml` — Automated CI running `verify_purity_threshold.py`.
- `CITATION.cff` & `.zenodo.json` — Citation and Zenodo archiving metadata.
- `LICENSE` — MIT License.

## References

- Z. Liu, T. Haug, Q. Ye, Z.-W. Liu, and I. Roth, *Triangle Criterion: A Mixed-State Magic Criterion with Applications in Distillation and Detection*, PRX Quantum **7**, 033016 (2026), [doi:10.1103/rcpf-8nh9](https://link.aps.org/doi/10.1103/rcpf-8nh9).
- M. Zurel and J. Davis, *Basis-independent stabilizerness and maximally noisy magic states*, [arXiv:2602.22336](https://arxiv.org/pdf/2602.22336) (2026).
- Z. Liu and Z.-W. Liu, *On the geometry and typicality of quantum magic*, [arXiv:2609.03944v2](https://arxiv.org/html/2609.03944v2) (2026).
- A. B. P. Junior *et al.*, *Geometric Analysis of the Stabilizer Polytope for Few-Qubit Systems*, [arXiv:2504.12518v1](https://arxiv.org/html/2504.12518v1) (2025).
