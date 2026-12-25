# Publication Copy-Paste Kit — Erdős Minimum Overlap Problem (#36)

## Title (for Zenodo, GitHub, OSF Preprints, arXiv)
**Certified Two-Sided Bounds for Erdős's Minimum Overlap Problem via Exact Integer Witnesses and Interval-Certified Fourier-Moment Duals**

## Short Abstract (Ready to Paste)
We present self-contained, computer-verified certificates establishing the tightened two-sided bracket $0.38055 < C_{1b} \le 0.380854836238126011409$ for the continuous constant $C_{1b}$ of Erdős's Minimum Overlap Problem (1955). For the lower bound, we formulate a symmetry-reduced 2D Fourier-moment dual at period $P = 3$ in which all higher-harmonic cosine multipliers satisfy $\alpha_k \le 0$, reducing the infinite-dimensional feasibility problem to a finite branch-and-bound tiling of the quarter-disk $[0, 53/128] \times [0, 23/32]$. Using only 8 unique dual certificates across 42 dyadic boxes (11.2 KB total), a standalone 35-digit interval-arithmetic verifier (`mpmath.iv` with closed-form trigonometric antiderivatives and exact rational tiling checks) rigorously proves $C_{1b} > 0.38055$ in under one minute on consumer hardware, improving upon White's (2022) published bound of $0.379005$ by $+0.001545$. For the upper bound, we provide an explicit step-function witness on $N = 438,272$ intervals ($D = 2^{50}$) verified in exact integer/rational arithmetic to satisfy $C_{1b} \le 0.380854836238126011409$, improving upon Majchrzak's prior benchmark by $1.224619 \times 10^{-13}$. All verification code and certificate files are openly released and require no trust in the underlying search procedure.

## Keywords
Erdős Minimum Overlap Problem, Erdős Problem 36, Additive Combinatorics, Computer-Assisted Proof, Interval Arithmetic, Fourier Analysis, Convex Duality, Certified Bounds

## Key Verification Numbers (Quick Reference)
- **Certified Lower Bound:** `C_1b > 0.38055` (`lower_cert_038055.json`, SHA-256: `146ffe0c38351f7944e0d872a0d8bdd0e42a3072e19557d8c2acc389124a9dce`)
- **Lower-Bound Minimum Certified Margin:** `+1.803490975305e-05` (35-digit `mpmath.iv`)
- **Certified Upper Bound:** `C_1b <= 0.380854836238126011409` (`witness_stepA_v2_438272.json`, SHA-256: `9693ce36e96aaa381e34b82feebf2d22735aef9ecab493e5db2a95899771f326`)
- **Exact Upper-Bound Rational:** `105796858282000458598291396604169705 / 277787881931613278126381553613275136`
- **Total Certified Bracket Width:** `0.000304836238126011409`
