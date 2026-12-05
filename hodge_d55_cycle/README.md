# `hodge_d55_cycle` — Explicit Algebraic Cycle & CM Elliptic Curve Extraction on $X_{55}^3$

## 1. Objective & Target Motive

This module provides the computational specification and algebraic geometry utilities for constructing an explicit algebraic correspondence realizing the $4$-dimensional complex multiplication (CM) abelian subvariety
$$M_{\alpha_1} \subset H^3(X_{55}^3), \qquad \alpha_1 = (1, 16, 26, 31, 36) \quad (\textstyle\sum_{x \in \alpha_1} x = 110 \equiv 0 \pmod{55}),$$
and lifting the resulting cycle via the Shioda–Katsura join $X_{55}^3 \times X_{55}^3 \dashrightarrow X_{55}^8$ to the exceptional Hodge class $\eta_{55} = \alpha_1 \sqcup \alpha_2$ ($\alpha_2 = 12\alpha_1 \bmod 55 = (12, 27, 37, 42, 47)$).

## 2. Established Structural Inputs

- **Pure Hodge Level $1$ on $X_{55}^3$**: Across all $40$ units $u \in (\mathbb{Z}/55\mathbb{Z})^\times$, $q_u(\alpha_1) \in \{2, 3\}$, so $M_{\alpha_1}$ has pure Hodge types $\{(2,1), (1,2)\}$ with $\Delta q(11) = 3 - 2 = 1 = h(-55)/4$.
- **Imprimitive CM Descent**: Within $\mathrm{Gal}(\mathbb{Q}(\zeta_5, \sqrt{-11})/\mathbb{Q}) \cong (\mathbb{Z}/5\mathbb{Z})^\times \times \{\pm 1\}$, the CM type $\Phi = \{(1,+1), (2,-1), (3,-1), (4,+1)\}$ has stabilizer of order $4$ fixing $K_0 = \mathbb{Q}(\sqrt{-55})$ ($\mathrm{Cl}(-55) \cong \mathbb{Z}/4\mathbb{Z}$). By Shimura–Taniyama theory, up to $\overline{\mathbb{Q}}$-isogeny:
  $$A_{\alpha_1} \sim E^4, \qquad \mathrm{End}_{\overline{\mathbb{Q}}}(E) \otimes \mathbb{Q} \cong \mathbb{Q}(\sqrt{-55}).$$
- **Absence of Direct Single-Curve Pullbacks**: Exhaustive enumeration confirms $0 / 504$ triples on $C_{55}$ (and $0$ primitive triples on $C_{110}, C_{165}, C_{220}$) carry the CM type of $\mathbb{Q}(\sqrt{-55})$.
- **Shioda–Katsura Curve-Tree Pullback $C_{55}^3 \dashrightarrow X_{55}^3$**: The $3$-curve configuration
  $$C_1 = (1, 16, 38), \quad C_2 = (17, 26, 12), \quad C_3 = (43, 31, 36)$$
  reproduces the Hodge type of $\alpha_1$ on all $40 / 40$ units, while Frobenius Jacobi sums $J(\alpha_1)/\ell$ at split primes $\ell \in \{331, 661, 881, 991, 1321\}$ match ideal class orders in $\mathrm{Cl}(-55)$.

## 3. Contents

- `target_spec.json` — Exact arithmetic invariants, $\mathrm{Cl}(-55)$ data, Frobenius Jacobi sum anchors for $\ell \equiv 1 \pmod{55}$, and Shioda–Katsura triple parameters.
- `cm_curve_models.py` — Reduced binary quadratic form enumerator for discriminant $D = -55$ ($h = 4$) and target specification loader for Hilbert class polynomial / explicit correspondence construction.
