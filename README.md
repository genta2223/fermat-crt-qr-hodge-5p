# `fermat-crt-qr-hodge-5p`

**Companion Data & Finite-Range Verification Suite for the $5p$ CRT–Quadratic-Residue Family of Hodge Characters on Fermat Hypersurfaces**

This repository archives the computational datasets, SHA-256 integrity manifests, manuscript draft, and deterministic verification scripts for the Chinese Remainder–quadratic-residue (CRT–QR) Hodge character family $\eta_{5p}$ ($p \equiv 11 \pmod{20}$, $d = 5p$) and the discrete character, quotient-orbit, and Reid–Tai weight analysis at $d = 55$.

---

## Audited Finite-Range Verification (`scripts/verify_5p_theorem.py`)

For a prime $p \equiv 11 \pmod{20}$ and degree $d = 5p$, define the exponent set
$$\eta_{5p} = \bigl\{\, x \in \{1, \dots, 5p - 1\} \;\big|\; x \bmod 5 \in \{1, 2\},\; x \bmod p \in \mathrm{QR}_p \,\bigr\}.$$

Across all $21$ primes $p < 1000$ in this residue class ($p = 11, 31, 71, \dots, 991$), `scripts/verify_5p_theorem.py` independently verifies (separating `[EXACT INTEGER CHECK]` items from `[NUMERICAL CHECK (float64 / 80-dps)]` consistency checks):

- **Claim A (Parry–Shioda Condition & Divisibility)**: $|\eta_{5p}| = p - 1$ and $\sum_{a \in \eta_{5p}} (ua \bmod 5p) = 5p(p-1)/2$ (with explicit `% (5p) == 0` checks) for every $u \in (\mathbb{Z}/5p\mathbb{Z})^\times$.
- **Claim B (Galois Orbits — Multiset vs Ordered Tuple)**: As an **exponent multiset** (identifying coordinate permutations), the $(\mathbb{Z}/5p\mathbb{Z})^\times$-orbit of $\eta_{5p}$ has cardinality $8$ with stabilizer $\{u : u \equiv 1 \pmod 5, (\frac{u}{p}) = +1\}$ of order $(p-1)/2$ (corresponding to $\mathbb{Q}(\zeta_5, \sqrt{-p}) \subset \mathbb{Q}(\zeta_{5p})$); as an **ordered Fermat character tuple**, its $(\mathbb{Z}/5p\mathbb{Z})^\times$-orbit has cardinality $4(p-1)$ ($40$ at $p=11$) with trivial stabilizer $\{1\}$.
- **Claim C (CRT Rank-1 Factorization, Parity Vanishing on $G_{\mathrm{std}}$, & Non-Membership)**: Under $\mathbb{Z}/5p\mathbb{Z} \cong \mathbb{Z}/5\mathbb{Z} \times \mathbb{Z}/p\mathbb{Z}$, $\mathbf{1}_{\eta_{5p}} = \mathbf{1}_{\{1,2\}} \otimes \mathbf{1}_{\mathrm{QR}_p}$ has exact rank $1$, evaluates to $w_{5p,1}(\eta_{5p}) = 1$, and satisfies $w_{5p,1}(g) \equiv 0 \pmod 2$ across all `105811 generator instances (counted with cyclic repetitions)` $g \in D_{5p} \cup S_5 \cup S_p$ of $G_{\mathrm{std}}(5p)$ over the $21$ primes, proving $\eta_{5p} \notin G_{\mathrm{std}}(5p)$ for each tested prime.
- **Claim D (CRT Slice Partition, Quadratic Character Dependence, & Class Number Formula)**: Partitioning $\eta_{5p} = \alpha_1 \sqcup \alpha_2$ by $x \bmod 5 \in \{1, 2\}$ satisfies $\sum_{x \in \alpha_r} x \equiv 0 \pmod{5p}$ and exact complementarity $q_u(\alpha_1) + q_u(\alpha_2) = (p-1)/2$. Moreover, $q_u(\alpha_1) \in \{q_+(p), q_-(p)\}$ depends solely on $\chi_{-5p}(u)$ and satisfies
  $$\Delta q(p) := q_-(p) - q_+(p) = \frac{h(-5p)}{4},$$
  with $\Delta q(p) = 1$ ($h(-5p) = 4$) occurring at $p \in \{11, 31, 71, 191, 311\}$ below $1000$.
- **Claim E ($d = 55$ Character Decomposition & Numerical Jacobi Sum Checks)**: Verification of $0$ inductive splits in $B_{55}$, $0/504$ single-curve $C_{55}$ character-signature matches, $40/40$ unit character-sum agreement on the $3$-triple configuration $\{(1,16,38), (17,26,12), (43,31,36)\}$, and floating-point Jacobi sum consistency checks $J(\eta_{55})/\ell^4$ vs $\mu_{10}$ and $J(\alpha_1)/\ell$ vs $\mu_{10}\mathcal{O}_{\mathbb{Q}(\sqrt{-55})}$.
- **Claim F (Dirichlet Character Sum Identity)**: With $S(1) = \sum_{x \in \alpha_1} x$ and $C = 5p(p-1)/2$,
  $$\sum_{x=1}^{5p-1} x\,\chi_{-5p}(x) = 8S(1) - 4C = -5p\,h(-5p).$$
- **$d = 55$ Quotient Character-Orbit, $H_{-55}(x)$, & Reid–Tai Weight Checks (Steps 3–5)**:
  - Exact check of the $4$ character combinations $u \in \{1, 2, 4, 8\}$ ($w_{55,1}=1$ for $u \in \{2, 8\}$), $0/10$ pure-$(1,1)$ splits among $C_{55} \times X_{55}^2$ character decompositions, exact $\mathbb{F}_\ell$-root counts of
    $$H_{-55}(x) = x^4 + 13136684625\,x^3 - 20948398473375\,x^2 + 172576736359017890625\,x - 18577989025032784359375,$$
    and 80-digit numerical $q$-expansion agreement (`tol = 1e-45`).
  - Character-orbit Hodge count $(0, 5, 5, 0)$ for the twisted $C_5$ action $\tau_1 = \tau \circ \mathrm{deck}^{11}$ (with $u=8$ inducing the $4$-cycle $1 \to 3 \to 4 \to 2 \to 1$ mod $5$), cyclic congruence $2a_r + 3a_{r+2} \equiv 0 \pmod{55}$ ($\det = 275$), exhaustive Reid–Tai junior inequality solutions $v = (11m)^5$ for $m = 1 \dots 10$, and rational Reid–Tai ages $\frac{6}{5}, \frac{7}{5}, \frac{8}{5}, \frac{9}{5} > 1$ at the $5$ fixed-point solutions over $P_1$. *(Scheme-theoretic cycle constructions and geometric correspondences on $X_{55}^3$ and $X_{55}^8$ remain ongoing work in `hodge_d55_cycle/` and are not claimed as proved theorems of the discrete scripts.)*

---

## Exploratory / Empirical Diagnostics (`experiments/diagnostics/`)

The directory `experiments/diagnostics/` archives standalone empirical and formal-lattice modules that are **strictly separate from the audited finite-range verification suite** (`scripts/verify_5p_theorem.py`):

- **Pilot A — Class-Number & $L(1, \chi_{-5p})$ Empirical Asymptotics ($p < 10^6$, $9,859$ primes)**:
  - Files: `pilotA_5p_asymptotics_1e6.json`, `pilotA_5p_asymptotics_1e6.png`, `run_pilotA_5p_asymptotics.py`.
  - Computes exact $h(-5p)$ and $\Delta q(p) = h(-5p)/4$ across all $9,859$ primes $p < 10^6$ with $p \equiv 11 \pmod{20}$, confirming strict oddness of $\Delta q(p)$ across all $9,859$ primes (`even_level_count = 0`, i.e., $h(-5p) \equiv 4 \pmod 8$), with $\Delta q(p) = 1$ occurring only at $p \in \{11, 31, 71, 191, 311\}$ in this range.
  - Shows **close empirical agreement with a family-adapted random Euler-product model inspired by Granville–Soundararajan** ($q \neq 5$), using the two-sample Kolmogorov–Smirnov distance as the primary descriptive metric (with the $p$-value reported only as a secondary reference), and observes **no departures from the chosen GRH-inspired asymptotic reference envelopes** (`lower_departures = 0`, `upper_departures = 0`).
- **Pilot B — Finite Odd Semiprime $d = qp$ CRT–QR Candidate Scan**:
  - Files: `pilotB_qp_family_scan.json`, `run_pilotB_qp_family_scan.py`.
  - Scans $q \in \{3, 5, 7, 11, 13\}$ and primes $7 \le p < 220$ with $p \equiv 3 \pmod 4$ ($p \neq q$), recording balanced half-subsets $A \subset (\mathbb{Z}/q\mathbb{Z})^\times$ ($1 \in A$) with at least $3$ Parry–Shioda-valid primes in the scan window, while explicitly checking `% d == 0` divisibility before dividing single-slice $\alpha_1$ sums by $d$.
  - Within this finite window, no candidates met the threshold for $q \in \{3, 7, 11\}$, whereas two multiplicatively equivalent subsets were detected at $q = 5$ ($A_2 = \{1,3\} \equiv 3 A_1 \pmod 5$ for $A_1 = \{1,2\}$) and at $q = 13$ ($A_2 = \{1,3,7,8,9,11\} \equiv 7 A_1 \pmod{13}$ for $A_1 = \{1,2,3,5,6,9\}$, both having multiset orbit size $8$ and odd parity $w = 1$, with single-slice $\alpha_1$ divisibility by $13p$ holding only when $p \equiv 1 \pmod{13}$). These finite-window observations do **not** establish a general theorem for arbitrary primes $q \equiv 1 \pmod 4$.
- **Formal Hodge Lattice Audit for Exceptional Degrees $d \in \{44, 51, 52, 55\}$**:
  - Files: `formal_lattice_44_51_52_55.json`, `verify_formal_lattice_44_51_52_55.py`.
  - Examines the four exceptional degrees $d \in \{44, 51, 52, 55\}$ excluded from the $d < 65$ theorem of `arXiv:2609.27301`.
  - Via exact unimodular Smith normal decomposition over $\mathbb{Z}$, multiprecision integer rank elimination, and standalone $\mathbb{F}_2$ Gaussian elimination, verifies that every $d \in \{44, 51, 52, 55\}$ satisfies:
    $$\dim_{\mathbb{Q}}\mathfrak{B}_d = \dim_{\mathbb{Q}}G_{\mathrm{std}}(d) \in \{33, 34, 39, 34\} \quad (\text{rational defect } 0), \qquad \dim_{\mathbb{F}_2}\!\bigl(\mathfrak{B}_d / (G_{\mathrm{std}}(d) + 2\mathfrak{B}_d)\bigr) = 1,$$
    with exact Smith Normal Form $\mathfrak{B}_d / G_{\mathrm{std}}(d) \cong \mathbb{Z}/2\mathbb{Z}$ (non-unit invariant factor `[2]`, unchanged upon adjoining all length-$4$ Hodge elements $\mathfrak{B}_d^{(4)}$).
  - **Geometric Caveat**: Vanishing rational defect $\dim_{\mathbb{Q}}\mathfrak{B}_d = \dim_{\mathbb{Q}}G_{\mathrm{std}}(d)$ in the formal character lattice $\mathfrak{B}_d$ (where relations combine generators across varying Fermat dimensions with signed coefficients) **does not immediately imply algebraicity of the corresponding Hodge cohomology classes on a fixed Fermat hypersurface $X_d^n$**.

---

## Frontier Computational Scans (`experiments/frontier/`)

The directory `experiments/frontier/` archives standalone empirical and computational scan datasets exploring formal-lattice quotients and CRT–QR parameter families beyond the core finite-range suite (archived as computational exploration data rather than general formal theorems):

- **Composite Degrees $65 \le d \le 120$ (`frontier_d65_120_scan.json`, $44$ degrees)**: Rational deficiency satisfies $\delta_{\mathbb{Q}}(d) = 0$ across all $44$ tested composite degrees, while $\mathbb{F}_2$ quotient dimension $\dim_{\mathbb{F}_2}\!\bigl(\mathfrak{B}_d / (G_{\mathrm{std}}(d) + 2\mathfrak{B}_d)\bigr) \ge 2$ occurs for $3$-prime-factor degrees.
- **Exact SNF of $Q_d = \mathfrak{B}_d / G_{\mathrm{std}}(d)$ (`frontier_snf_quotients.json`)**: Exact Smith Normal Form yields $Q_d \cong \mathbb{Z}/2\mathbb{Z}$ for $d \in \{44, 51, 52, 55\}$ and $Q_d \cong (\mathbb{Z}/2\mathbb{Z})^2$ for $d \in \{66, 70\}$.
- **Old vs. New Mod-$2$ Decomposition (`frontier_old_new_atoms_d150_210.json`, $4 \le d \le 150$ plus $d = 210$)**: Across the scanned range, all primitive (`NEW > 0`) mod-$2$ obstructions occur exclusively at $2$-prime atomic degrees $pq$ and $4p$, with zero primitive $3$-prime or $4$-prime obstructions observed.
- **Doubly-Infinite $(q, p)$ CRT–QR Family & $d = 4p$ Atomic Scan (`frontier_qp_doubly_infinite_scan.json`, `frontier_d4p_atomic_scan.json`)**: For $(q, p)$ with $q \equiv 5 \pmod 8$, $p \equiv 3 \pmod 4$, and biquadratic symbol $(p/q)_4 = 1$: All 33 tested pairs satisfy the recorded Hodge, orbit, parity, and class-number identities. (Specifically, multiset orbit size $8$, parity $w = 1$, and odd $\Delta q = h(-qp)/4$; additionally, $d = 4p$ with $p \equiv 1 \pmod 8$ yields $12/12$ pairs with $2$-valued $\chi_{-4p}$ character dependence and $\Delta q = h(-4p)/2$.)
- **Universal Distribution $\mathbb{F}_2$-Rank Scan (`frontier_omega4_universal_dist_scan.json`, $\omega(d) \in \{3, 4\}$, up to $d = 1155$)**: Observed $\dim_{\mathbb{F}_2}(Q_d / 2Q_d) = 2^{\omega(d)-1} - 1$ for $d \not\equiv 2 \pmod 4$ (giving $7$ at $d = 420, 840, 1155$) and $2^{\omega(d)-2}$ for $d \equiv 2 \pmod 4$ (giving $4$ at $d = 210, 330, 390, 630$), matching the Kubert–Sinnott 2-torsion rank pattern.
- **Explicit 4-Prime Atomic ($w_4 = 1$) Positive Hodge Character Extraction (`frontier_4prime_atomic_extraction.json`, `frontier_cheat_machine_4prime_min.json`, `frontier_cheat_machine_d1155_lns.json`)**: Explicit 4-prime atomic ($w_4 = 1$) positive Hodge characters extracted at $d = 420$ (raw $L = 60$, compressed to multiplicity-free $L = 16$ via hybrid GPU/MILP) and $d = 1155$ (raw $L = 192$, compressed to $L = 146$ via CUDA affine projection + LNS MILP).
- **Quadruple-Infinite 4-Prime CRT–QR Family (`frontier_4prime_crt_qr_family.json`)**: Quadruple-infinite 4-prime CRT-QR family $(q, p_1, p_2, p_3)$ under transitive tournament conditions: verified $(5, 11, 59, 71)$ ($d = 230{,}395, h(-d) = 64$) and $(5, 31, 59, 71)$ ($d = 649{,}295, h(-d) = 768$) across all 32 cosets, with $w_4 = 1$, 4-valued biquadratic descent, $32 \mid h(-d)$, and `total_hodge_level = h(-d)/16 + h(-qp_3)/4` yielding `5` and `49`.
- **Verification Patch — Claim E ($q = 13$) & Global Minimum Length Proof at $d = 420$ (`frontier_verification_patch_claimE_d420.json`)**: Claim E numerical verification for $q = 13$: $(13, 3)$ ($\ell = 79$) gives $\widetilde{j} = \zeta_6^5 \in \mu_6$ (error $1.32 \times 10^{-14}$), and $(13, 79)$ ($\ell = 6163$) gives $\widetilde{j} = -1 \in \{\pm 1\}$ (error $3.60 \times 10^{-14}$). Global minimum length proof at $d = 420$: lossless symmetry breaking ($v_1 \ge 1$) with HiGHS MILP proves $L_{\min} = 16$ (`proven_global_optimal = true`) for 4-prime atomic ($w_4 = 1$) even-length positive Hodge characters.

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
│       └── *.png (6 figures)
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
    ├── diagnostics/
    │   ├── CHECKSUMS.sha256
    │   ├── formal_lattice_44_51_52_55.json
    │   ├── pilotA_5p_asymptotics_1e6.json
    │   ├── pilotA_5p_asymptotics_1e6.png
    │   ├── pilotB_qp_family_scan.json
    │   ├── run_pilotA_5p_asymptotics.py
    │   ├── run_pilotB_qp_family_scan.py
    │   └── verify_formal_lattice_44_51_52_55.py
    └── frontier/
        ├── CHECKSUMS.sha256
        ├── frontier_4prime_atomic_extraction.json
        ├── frontier_4prime_crt_qr_family.json
        ├── frontier_cheat_machine_4prime_min.json
        ├── frontier_cheat_machine_d1155_lns.json
        ├── frontier_d4p_atomic_scan.json
        ├── frontier_d65_120_scan.json
        ├── frontier_old_new_atoms_d150_210.json
        ├── frontier_omega4_universal_dist_scan.json
        ├── frontier_qp_doubly_infinite_scan.json
        ├── frontier_snf_quotients.json
        └── frontier_verification_patch_claimE_d420.json
```

---

## Quick Start (Zero External Dependencies & `python -O` Safe)

```bash
python -O scripts/verify_5p_theorem.py
```

Expected final output: `FINAL VERDICT: ALL PASSED`.
