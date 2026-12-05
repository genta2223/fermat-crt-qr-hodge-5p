# `fermat-crt-qr-hodge-5p`

**Companion Data & Exact Verification Suite for the $5p$ CRT–Quadratic-Residue Family of Exceptional Hodge Classes on Fermat Hypersurfaces**

This repository archives the computational datasets, SHA-256 integrity manifests, LaTeX manuscript template, and deterministic integer/high-precision verification scripts for the infinite family of rank-one Chinese Remainder–quadratic-residue (CRT–QR) Hodge classes $\eta_{5p}$ on Fermat hypersurfaces $X_{5p}^{p-3}$ ($p \equiv 11 \pmod{20}$) and the complex multiplication (CM) quotient geometry of $X_{55}^3$.

---

## Mathematical Overview

For every prime $p \equiv 11 \pmod{20}$ and degree $d = 5p$, define the character index set
$$\eta_{5p} = \bigl\{\, x \in \{1, \dots, 5p - 1\} \;\big|\; x \bmod 5 \in \{1, 2\},\; x \bmod p \in \mathrm{QR}_p \,\bigr\}.$$

Across all $21$ primes $p < 1000$ in this residue class ($p = 11, 31, 71, \dots, 991$), `scripts/verify_5p_theorem.py` independently verifies from first principles:

- **Claim A (Parry–Shioda Hodge Condition & Stickelberger Valuation)**: $|\eta_{5p}| = p - 1$ and $\sum_{a \in \eta_{5p}} (ua \bmod 5p) = 5p(p-1)/2$ for every $u \in (\mathbb{Z}/5p\mathbb{Z})^\times$, defining a middle-dimensional Hodge class on $X_{5p}^{p-3}$.
- **Claim B (Galois Orbits — Multiset vs Ordered Tuple)**: As an **exponent multiset** (identifying coordinate permutations), the $(\mathbb{Z}/5p\mathbb{Z})^\times$-orbit of $\eta_{5p}$ has constant cardinality $8$ with stabilizer $\{u : u \equiv 1 \pmod 5, (\frac{u}{p}) = +1\}$ of order $(p-1)/2$ (fixed subfield $\mathbb{Q}(\zeta_5, \sqrt{-p}) \subset \mathbb{Q}(\zeta_{5p})$); as an **ordered Fermat character tuple**, its $(\mathbb{Z}/5p\mathbb{Z})^\times$-orbit has cardinality $4(p-1)$ ($40$ at $p=11$) with trivial stabilizer $\{1\}$.
- **Claim C (CRT Rank-1 Factorization, Parity Vanishing on $G_{\mathrm{std}}$, & Non-Membership)**: Under $\mathbb{Z}/5p\mathbb{Z} \cong \mathbb{Z}/5\mathbb{Z} \times \mathbb{Z}/p\mathbb{Z}$, $\mathbf{1}_{\eta_{5p}} = \mathbf{1}_{\{1,2\}} \otimes \mathbf{1}_{\mathrm{QR}_p}$ has exact rank $1$, evaluates to $w_{5p,1}(\eta_{5p}) = 1$, and satisfies $w_{5p,1}(g) \equiv 0 \pmod 2$ across all `105811 generator instances (counted with cyclic repetitions)` $g \in D_{5p} \cup S_5 \cup S_p$ of $G_{\mathrm{std}}(5p)$ over the $21$ primes, proving $\eta_{5p} \notin G_{\mathrm{std}}(5p)$ for each tested prime.
- **Claim D (Shioda–Katsura Join Split, Quadratic Descent, & Class Number Formula)**: Splitting $\eta_{5p} = \alpha_1 \sqcup \alpha_2$ by $x \bmod 5 \in \{1, 2\}$ realizes $\eta_{5p}$ via the join $X_{5p}^{(p-5)/2} \times X_{5p}^{(p-5)/2} \dashrightarrow X_{5p}^{p-3}$ with exact Hodge complementarity $q_u(\alpha_1) + q_u(\alpha_2) = (p-1)/2$. Moreover, $q_u(\alpha_1)$ depends only on $\chi_{-5p}(u)$ and satisfies
  $$\Delta q(p) := q_-(p) - q_+(p) = \frac{h(-5p)}{4}.$$
  In particular, Hodge level $1$ ($\Delta q(p) = 1 \Longleftrightarrow h(-5p) = 4$, giving $A_{\alpha_1} \sim E^4$) occurs for $p \in \{11, 31, 71, 191, 311\}$ below $1000$.
- **Claim E ($d = 55$ Join, Shioda–Katsura Curve-Tree, & Jacobi Sum Audit)**: Verification of zero inductive $B_{55}$ splits, zero single-curve CM matches on $C_m$ ($m \in \{55, 110, 165, 220\}$), the $3$-curve Shioda–Katsura pullback $C_{55}^3 \dashrightarrow X_{55}^3$ via $\{(1,16,38), (17,26,12), (43,31,36)\}$, and Jacobi sum Frobenius eigenvalues $J(\eta_{55})/\ell^4 \in \mu_{10}$ and $J(\alpha_1)/\ell$ vs $\mathrm{Cl}(-55) \cong \mathbb{Z}/4\mathbb{Z}$.
- **Claim F (Dirichlet Character Sum Master Identity)**: With $S(1) = \sum_{x \in \alpha_1} x$ and $C = 5p(p-1)/2$,
  $$\sum_{x=1}^{5p-1} x\,\chi_{-5p}(x) = 8S(1) - 4C = -5p\,h(-5p).$$
- **Geometry Steps 3–5 ($Y \times Y$ Endomorphisms, $H_{-55}(x)$, Twisted Quotient $Z_1$, & Reid–Tai Kodaira Audit)**:
  - On $Y = X_{55}^3 / G_{\alpha_1}$ ($w^{55} = u_0^1 u_1^{16} u_2^{36} u_3^{26} u_4^{31}$ on $\sum u_i = 0 \subset \mathbb{P}^4$), the $4$ Hodge endomorphisms $u \in \{1, 2, 4, 8\}$ on $Y \times Y$ decompose into $2$ standard ($w_{55,1}=0$) and $2$ non-standard ($w_{55,1}=1$, including $\eta_{55}$ at $u=8$) classes; $0/10$ inductive splits $C_{55} \times X_{55}^2 \dashrightarrow X_{55}^3$ yield a pure $(1,1)$ surface factor; and 80-digit computation confirms the exact Hilbert class polynomial
    $$H_{-55}(x) = x^4 + 13136684625\,x^3 - 20948398473375\,x^2 + 172576736359017890625\,x - 18577989025032784359375.$$
  - The twisted $C_5$ quotient threefold $Z_1 = Y / \langle \tau \circ \mathrm{deck}^{11} \rangle$ achieves pure Hodge level $1$ with row-3 Hodge numbers $(0, 5, 5, 0)$ and intermediate Jacobian $J^3(Z_1) \sim E_{-55}^4 \times E_{-11}$, on which $\eta_{55}$ ($u=8$) permutes the $\delta_5$-eigenspaces via the $4$-cycle $1 \to 3 \to 4 \to 2 \to 1$.
  - Cyclic junior relations $2a_r + 3a_{r+2} \equiv 0 \pmod{55}$ ($\det = 275$) establish $P_m(\widetilde{Y}) = 1$ and $P_m(\widetilde{Z}_1) = \mathbf{1}_{5 \mid m}$ ($m = 1 \dots 10$), giving $\kappa(\widetilde{Y}) = \kappa(\widetilde{Z}_1) = 0$ and $5K_{\widetilde{Z}_1} \sim 0$, while the $5$ isolated fixed points of $\tau_1$ over $P_1$ have strictly terminal Reid–Tai ages $\frac{6}{5}, \frac{7}{5}, \frac{8}{5}, \frac{9}{5} > 1$.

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
│   ├── geom3_d55_Y_endomorphisms_and_H55.json
│   ├── geom4_d55_Z1_pure_level1_quotient.json
│   ├── geom5_d55_kodaira_reid_tai.json
│   └── figures/
│       ├── step4b_5beam_lighthouse_dashboard.png
│       ├── geom1_d55_d33_shioda_katsura.png
│       ├── geom2_d55_cm_descent_and_class_number.png
│       ├── geom3_d55_Y_endomorphisms_and_H55.png
│       ├── geom4_d55_Z1_pure_level1_quotient.png
│       └── geom5_d55_kodaira_reid_tai.png
├── scripts/
│   └── verify_5p_theorem.py
├── paper/
│   ├── main.tex
│   └── claims_A_to_F_certificate.txt
├── hodge_d55_cycle/
│   ├── README.md
│   ├── target_spec.json
│   └── cm_curve_models.py
└── experiments/
    └── diagnostics/
        ├── CHECKSUMS.sha256
        ├── pilotA_5p_asymptotics_1e6.json
        ├── pilotA_5p_asymptotics_1e6.png
        ├── pilotB_qp_family_scan.json
        ├── run_pilotA_5p_asymptotics.py
        └── run_pilotB_qp_family_scan.py
```

---

## Exploratory / Empirical Diagnostics (`experiments/diagnostics/`)

The directory `experiments/diagnostics/` archives standalone empirical and structural exploration modules that are **strictly separate from the audited finite-range verification suite** (`scripts/verify_5p_theorem.py`):

- **Pilot A — Large-Scale Class-Number & $L(1, \chi_{-5p})$ Asymptotics ($p < 10^6$, $9,859$ primes)**:
  - Evaluates $\Delta q(p) = h(-5p)/4$ and $L(1, \chi_{-5p})$ across all $9,859$ primes $p < 10^6$ with $p \equiv 11 \pmod{20}$ (`pilotA_5p_asymptotics_1e6.json` / `.png`, reproduced by `run_pilotA_5p_asymptotics.py`).
  - Empirical distribution of $L(1, \chi_{-5p})$ matches the **Granville–Soundararajan random Euler product** ($q \neq 5$) universality law (`KS = 0.00454`, $p\text{-value} = 0.9872$), with $0$ violations of conditional GRH extremal bounds (`min_ratio_to_lower = 1.101`, `max_ratio_to_upper = 0.655`).
  - Observes strict odd parity of $\Delta q(p)$ (equivalently $h(-5p) \equiv 4 \pmod 8$, consistent with genus theory for fundamental discriminant $-5p$ with two prime factors), with Hodge level $1$ ($\Delta q(p) = 1$) occurring solely at $p \in \{11, 31, 71, 191, 311\}$ below $10^6$.
- **Pilot B — General Odd Semiprime $d = qp$ CRT–QR Family Scan**:
  - Scans odd prime factors $q$ and residue subsets $A \subset (\mathbb{Z}/q\mathbb{Z})^\times$ (`pilotB_qp_family_scan.json`, reproduced by `run_pilotB_qp_family_scan.py`).
  - Observes that no analogous rank-one CRT–QR exceptional family arises for $q \equiv 3 \pmod 4$, whereas for $q \equiv 1 \pmod 4$ (e.g. $q = 5$ and $q = 13$) families with multiset Galois orbit length $8$ and odd CRT parity obstruction ($w = 1 \implies \eta_{qp} \notin G_{\mathrm{std}}(qp)$) exist.

---

## Quick Start (Zero External Dependencies & `python -O` Safe)

`scripts/verify_5p_theorem.py` uses only the Python 3 standard library (`math`, `cmath`, `decimal`, `fractions`, `itertools`, `hashlib`, `json`), employs explicit `VerificationError` guards (zero `assert` statements, invariant under `python -O`), and separates finite-range `[EXACT INTEGER CHECK]` items ($p < 1000$, $21$ primes) from `[NUMERICAL CHECK (float64 / 80-dps)]` consistency checks:

```bash
python -O scripts/verify_5p_theorem.py
```

Expected final output: `FINAL VERDICT: ALL PASSED`, simultaneously regenerating `paper/claims_A_to_F_certificate.txt`.
