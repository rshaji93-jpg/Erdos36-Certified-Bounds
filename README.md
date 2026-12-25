# Certified Two-Sided Bounds for Erdős's Minimum Overlap Problem (Erdős Problem #36)

**Author:** Shaji Raj Joseph  
**Date:** December 25, 2026  
**ORCID:** [0009-0009-4331-0790](https://orcid.org/0009-0009-4331-0790)  
**Preprint PDF (Zenodo DOI):** [10.5281/zenodo.25639586](https://doi.org/10.5281/zenodo.25639586) | [Direct PDF in Repo](./Erdos36_Preprint_Shaji_Raj_Joseph.pdf)  
**Verified Dataset & Certificates (Zenodo DOI):** [10.5281/zenodo.25631894](https://doi.org/10.5281/zenodo.25631894)
**Problem:** Erdős's Minimum Overlap Problem (1955), continuous formulation ($C_{1b}$)

## Overview

This repository contains self-contained, independently verifiable mathematical certificates establishing a tightened two-sided bracket for the Erdős Minimum Overlap constant $C_{1b}$:

$$0.38055 < C_{1b} \le 0.380854836238126011409$$

* **Certified Lower Bound ($C_{1b} > 0.38055$):** Proved via a compact **8-certificate, 42-box Fourier-Moment Dual** over the symmetry-reduced 2D first-harmonic quarter-disk ($P = 3$, $\omega_k = 2\pi k/3$), verified with **35-digit rigorous interval arithmetic** (`mpmath.iv`) and **exact rational tiling coverage** (`fractions.Fraction`) with zero floating-point trust. This improves upon the published lower bound of White (2022) ($0.379005$) by $+0.001545$ using an 11 KB certificate verifiable in ~45 seconds on a standard laptop.
* **Certified Upper Bound ($C_{1b} \le 0.380854836238126011409$):** Achieved by an explicit step-function witness on $N = 438,272$ grid points ($D = 2^{50}$), improving upon Majchrzak's prior benchmark ($0.380854836238248473341$) by $1.224619 \times 10^{-13}$ and verified in exact integer/rational arithmetic.

## Mathematical Independence from the Search Procedure

The internal optimization and search heuristics used to discover the primal witness and dual multipliers are intentionally treated as a black box and omitted. **Mathematical validity depends exclusively on the self-contained certificate artifacts and the open-source verifiers.** Any mathematician or referee can independently check every inequality from first principles without trusting any external solver, floating-point computation, or search code.

## Contents

| File | Role | Verification Standard |
| :--- | :--- | :--- |
| `lower_cert_038055.json` | 8 dual certificates + 42 dyadic 2D boxes proving $C_{1b} > 0.38055$ | `mpmath.iv` (35-digit) + exact `Fraction` |
| `verify_lower.py` | Standalone zero-float-trust lower-bound verifier | Python 3 + `mpmath` |
| `PUBLICATION_ABSTRACT.md` | Ready-to-use abstract and mathematical summary for Zenodo, GitHub, and preprints | Documentation |
| `CITATION.cff` | Standard academic citation metadata | CFF 1.2.0 |
| `LICENSE` | Dual license (MIT for code, CC-BY-4.0 for data/certificates) | Open Academic |
| `CHECKSUMS.sha256` | SHA-256 cryptographic checksums of package files | SHA-256 |
| `witness_stepA_v2_438272.json` *(companion file)* | Exact upper-bound witness ($N=438,272$, $D=2^{50}$) | Exact integer arithmetic (`verify.py`) |

*(Note: Because `witness_stepA_v2_438272.json` is 5.5 MB, copy it alongside `verify.py` into this folder before uploading to Zenodo/GitHub, or run `auto_publish_and_record.ps1` to stage it automatically.)*

## Independent Verification (Quick Start)

### 1. Verify the Lower Bound ($C_{1b} > 0.38055$)

Requirements: Python 3.9+ and `mpmath` (`pip install mpmath`).

```bash
python verify_lower.py lower_cert_038055.json
```

Expected output (~45 seconds on a standard laptop):
```text
RESULT   : PASS — ALL 42 BOXES & 8 CERTIFICATES RIGOROUSLY VERIFIED!
Min margin_lo : +1.803490975305e-05 (at box #21)
Verified lower bound : C_1b > 0.38055
```

### 2. Verify the Upper Bound ($C_{1b} \le 0.380854836238126011409$)

Place `witness_stepA_v2_438272.json` and the standard exact-integer `verify.py` in this folder and run:

```bash
python verify.py witness_stepA_v2_438272.json
```

Expected exact rational peak:
```text
105796858282000458598291396604169705 / 277787881931613278126381553613275136
= 0.380854836238126011409...
```

## Cryptographic Integrity (SHA-256)

* `lower_cert_038055.json`: `146ffe0c38351f7944e0d872a0d8bdd0e42a3072e19557d8c2acc389124a9dce`
* `verify_lower.py`: `666ae373916fc43e0df05bc43800967ef37f2fe917581de2202c7872d4133b66`
* `witness_stepA_v2_438272.json`: `9693ce36e96aaa381e34b82feebf2d22735aef9ecab493e5db2a95899771f326`

## Mathematical Proof Outline (Lower Bound)

For any measurable $f: [-1, 1] \to [0, 1]$ with $\int_{-1}^1 f(t)\,dt = 1$, set $h(t) = f(t) - \frac{1}{2} \in [-\frac{1}{2}, \frac{1}{2}]$ with $\int_{-1}^1 h = 0$, and let $C_f(z) = \int f(t)(1 - f(t - z))\,dt$ with $M(f) = \sup_z C_f(z)$.

1. **Symmetry Reduction:** Using the overlap-preserving symmetries $h(t) \mapsto -h(t)$ and $h(t) \mapsto h(-t)$, every feasible $f$ is equivalent to one with first-harmonic Fourier moments $a_1 \ge 0$ and $b_1 \ge 0$ at $\omega_1 = 2\pi/3$. Elementary rearrangement bounds give $a_1 \le \frac{3\sqrt{3}}{4\pi} < \frac{53}{128}$ and $b_1 \le \frac{9}{4\pi} < \frac{23}{32}$.
2. **Fourier-Moment Identity & Convex Dual:** At frequencies $\omega_k = 2\pi k / 3$ ($k = 1, \dots, K$), Parseval's convolution identity relates the cosine/sine moments of $C_f$ to $(a_k, b_k)$ via $S(\omega_k) = 2\sin(\omega_k)/\omega_k$. Enforcing $\alpha_k = -c_k \le 0$ for all $k \ge 2$ yields a jointly convex dual inequality whose left-hand side separates cleanly into an $L^1$ integral $\frac{1}{2}\int_{-1}^1 |g(t)|\,dt$ and a 2D quadratic form in $(a_1, b_1)$, while the right-hand side is bounded above by the exact bathtub envelope $B(M)$ subject to $0 \le C_f(z) \le M$ and $C_f(z) + C_f(-z) \le 2 - |z|$.
3. **Zero-Float-Trust Verification:** Every integral is bounded rigorously in 35-digit `mpmath.iv` interval arithmetic using closed-form trigonometric antiderivatives on sign-certified subintervals and rigorous local second-order Taylor bounds on near-zero cells. Complete coverage of $[0, 53/128] \times [0, 23/32]$ by the 42 dyadic boxes is checked over exact `fractions.Fraction` rationals.
