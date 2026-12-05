# `fermat-crt-qr-hodge-5p`

**Companion Data & Exact Verification Suite for the $5p$ CRT–Quadratic-Residue Family of Exceptional Hodge Classes on Fermat Hypersurfaces**

This repository archives the computational datasets, SHA-256 integrity manifests, LaTeX manuscript template, and deterministic integer verification scripts for the infinite family of rank-one Chinese Remainder–quadratic-residue (CRT–QR) Hodge classes $\eta_{5p}$ on Fermat hypersurfaces $X_{5p}^{p-3}$ ($p \equiv 11 \pmod{20}$) and the imprimitive complex multiplication (CM) descent on $X_{55}^3$.

---

## Mathematical Overview

For every prime $p \equiv 11 \pmod{20}$ and degree $d = 5p$, define the character index set
$$\eta_{5p} = \bigl\{\, x \in \{1, \dots, 5p - 1\} \;\big|\; x \bmod 5 \in \{1, 2\},\; x \bmod p \in \mathrm{QR}_p \,\bigr\}.$$

Across all $21$ primes $p < 1000$ in this residue class ($p = 11, 31, 71, \dots, 991$), `scripts/verify_5p_theorem.py` independently verifies from first principles:

- **Claim A (Parry–Shioda Hodge Condition & Stickelberger Valuation)**: $|\eta_{5p}| = p - 1$ and $\sum_{a \in \eta_{5p}} (ua \bmod 5p) = 5p(p-1)/2$ for every $u \in (\mathbb{Z}/5p\mathbb{Z})^\times$, defining a middle-dimensional Hodge class on $X_{5p}^{p-3}$.
- **Claim B (Galois Orbit & CM Subfield)**: The $(\mathbb{Z}/5p\mathbb{Z})^\times$-orbit of $\eta_{5p}$ has constant cardinality $8$, with stabilizer $\{u : u \equiv 1 \pmod 5, (\frac{u}{p}) = +1\}$ of order $(p-1)/2$ fixing $\mathbb{Q}(\zeta_5, \sqrt{-p})$.
- **Claim C (CRT Rank-1 Factorization & Parity)**: Under $\mathbb{Z}/5p\mathbb{Z} \cong \mathbb{Z}/5\mathbb{Z} \times \mathbb{Z}/p\mathbb{Z}$, $\mathbf{1}_{\eta_{5p}} = \mathbf{1}_{\{1,2\}} \otimes \mathbf{1}_{\mathrm{QR}_p}$ has exact rank $1$ and evaluates to $1$ on the CRT parity functional $w_{5p,1}$.
- **Claim D (Shioda–Katsura Join Split, Quadratic Descent, & Class Number Formula)**: Splitting $\eta_{5p} = \alpha_1 \sqcup \alpha_2$ by $x \bmod 5 \in \{1, 2\}$ realizes $\eta_{5p}$ via the join $X_{5p}^{(p-5)/2} \times X_{5p}^{(p-5)/2} \dashrightarrow X_{5p}^{p-3}$ with exact Hodge complementarity $q_u(\alpha_1) + q_u(\alpha_2) = (p-1)/2$. Moreover, $q_u(\alpha_1)$ depends only on $\chi_{-5p}(u)$ and satisfies
  $$\Delta q(p) := q_-(p) - q_+(p) = \frac{h(-5p)}{4}.$$
  In particular, Hodge level $1$ ($\Delta q(p) = 1 \Longleftrightarrow h(-5p) = 4$, giving $A_{\alpha_1} \sim E^4$) occurs for $p \in \{11, 31, 71, 191, 311\}$ below $1000$.
- **Claim E ($d = 55$ Geometric & Frobenius Audit)**: Verification of zero inductive $B_{55}$ splits, zero single-curve CM matches on $C_m$ ($m \in \{55, 110, 165, 220\}$), the 3-curve Shioda–Katsura pullback $C_{55}^3 \dashrightarrow X_{55}^3$ via $\{(1,16,38), (17,26,12), (43,31,36)\}$, and Jacobi sum Frobenius eigenvalues $J(\eta_{55})/\ell^4 \in \mu_{10}$ and $J(\alpha_1)/\ell$ vs $\mathrm{Cl}(-55) \cong \mathbb{Z}/4\mathbb{Z}$.
- **Claim F (Dirichlet Character Sum Master Identity)**: With $S(1) = \sum_{x \in \alpha_1} x$ and $C = 5p(p-1)/2$,
  $$\sum_{x=1}^{5p-1} x\,\chi_{-5p}(x) = 8S(1) - 4C = -5p\,h(-5p).$$

---

## Repository Structure

```text
fermat-crt-qr-hodge-5p/
├── README.md
├── LICENSE
├── data/
│   ├── CHECKSUMS.sha256
│   ├── step5_5p_infinite_family_p1000.json
│   ├── geom1_d55_d33_shioda_katsura.json
│   ├── geom2_d55_cm_descent_and_class_number.json
│   └── figures/
│       ├── geom1_d55_d33_shioda_katsura.png
│       ├── geom2_d55_cm_descent_and_class_number.png
│       └── step4b_5beam_lighthouse_dashboard.png
├── scripts/
│   └── verify_5p_theorem.py
├── paper/
│   ├── main.tex
│   └── claims_A_to_F_certificate.txt
└── hodge_d55_cycle/
    ├── README.md
    ├── target_spec.json
    └── cm_curve_models.py
```

---

## Quick Start (Zero External Dependencies)

`scripts/verify_5p_theorem.py` uses only the Python 3 standard library (`math`, `cmath`, `itertools`, `hashlib`, `json`) so that reviewers can audit every claim without third-party packages:

```bash
python scripts/verify_5p_theorem.py
```

Expected final output: `FINAL VERDICT: ALL PASSED`, simultaneously regenerating `paper/claims_A_to_F_certificate.txt`.
