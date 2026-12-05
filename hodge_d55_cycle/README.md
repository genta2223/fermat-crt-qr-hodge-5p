# `hodge_d55_cycle` — Explicit Algebraic Cycle, Hilbert Class Polynomial $H_{-55}(x)$, & Twisted Quotient $Z_1$

## 1. Objective & Target Motive

This directory contains the arithmetic and working geometric target specifications for investigating an explicit algebraic correspondence toward the $4$-dimensional CM Hodge sub-structure
$$M_{\alpha_1} \subset H^3(X_{55}^3), \qquad \alpha_1 = (1, 16, 26, 31, 36) \quad (\textstyle\sum_{x \in \alpha_1} x = 110 \equiv 0 \pmod{55}),$$
and its join relation with $\eta_{55} = \alpha_1 \sqcup \alpha_2$ ($\alpha_2 = 12\alpha_1 \bmod 55 = (12, 27, 37, 42, 47)$) on $X_{55}^8$. *(Note: Scheme-theoretic cycle realization on fixed Fermat hypersurfaces remains a working research target rather than an established theorem of the repository's discrete verification scripts; in particular, vanishing rational defect $\dim_{\mathbb{Q}}\mathfrak{B}_{55} = \dim_{\mathbb{Q}}G_{\mathrm{std}}(55) = 34$ in the formal character lattice does not by itself construct a geometric cycle on $X_{55}^8$.)*

## 2. Exact Hilbert Class Polynomial $H_{-55}(x)$

In $\mathrm{Gal}(\mathbb{Q}(\zeta_5, \sqrt{-11})/\mathbb{Q}) \cong (\mathbb{Z}/5\mathbb{Z})^\times \times \{\pm 1\}$, the CM type $\Phi = \{(1,+1), (2,-1), (3,-1), (4,+1)\}$ of $M_{\alpha_1}$ has stabilizer of order $4$ fixing $K_0 = \mathbb{Q}(\sqrt{-55})$ ($\mathrm{Cl}(-55) \cong \mathbb{Z}/4\mathbb{Z}$), giving $A_{\alpha_1} \sim E_{-55}^4$. Evaluating the $j$-invariant at 60-digit precision across the $4$ reduced binary quadratic forms $(1,1,14), (2,-1,7), (2,1,7), (4,3,4)$ yields the exact integer Hilbert class polynomial:
$$H_{-55}(x) = x^4 + 13136684625\,x^3 - 20948398473375\,x^2 + 172576736359017890625\,x - 18577989025032784359375.$$

## 3. Pure Hodge Level-1 Twisted Quotient Threefold $Z_1 = Y / \langle \tau \circ \mathrm{deck}^{11} \rangle$

Let $Y = X_{55}^3 / G_{\alpha_1}$ be the cyclic degree-$55$ quotient threefold
$$Y : w^{55} = u_0^1 u_1^{16} u_2^{36} u_3^{26} u_4^{31} \quad \text{on } \sum_{i=0}^4 u_i = 0 \subset \mathbb{P}^4,$$
whose ordered weights satisfy the cyclic shift $31 \cdot (1, 16, 36, 26, 31) \equiv (31, 1, 16, 36, 26) \pmod{55}$ and the exact congruence $2 a_r + 3 a_{r+2} \equiv 0 \pmod{55}$. Because $31 \cdot 11 \equiv 11 \pmod{55}$, the coordinate cyclic shift $\tau$ commutes with the order-$5$ deck transformation $\delta_5 = \mathrm{deck}^{11}$, defining the twisted order-$5$ automorphism $\tau_1 = \tau \circ \mathrm{deck}^{11}$:

- **Pure Hodge Level $1$ & Intermediate Jacobian**: While $Y$ has $H^3_{\mathrm{prim}}$ Hodge numbers $(1, 26, 26, 1)$ and the untwisted quotient $Z_0 = Y / \langle \tau \rangle$ retains $(1, 6, 6, 1)$, the twisted quotient $Z_1 = Y / \langle \tau_1 \rangle$ eliminates the Calabi–Yau sector completely, achieving row-3 Hodge numbers **$(0, 5, 5, 0)$** ($\dim H^3_{\mathrm{prim}}(Z_1) = 10$) and intermediate Jacobian
  $$J^3(Z_1) \sim E_{-55}^4 \times E_{-11}.$$
- **Order-4 Eigenspace Action of $\eta_{55}$**: On $Z_1 \times Z_1$, the residual $\delta_5$-eigenspaces $(\zeta_5^1, \zeta_5^2, \zeta_5^3, \zeta_5^4)$ of $M_{\alpha_1}$ are permuted by the target class $\eta_{55}$ ($u = 8$) as a single $4$-cycle $1 \to 3 \to 4 \to 2 \to 1$.
- **Kodaira Dimension & Strictly Terminal Reid–Tai Ages**: Across all $10$ boundary vertices of $Y$, the cyclic junior relations $2 v_r + 3 v_{r+2} \ge 55 m$ ($\det(2I + 3P^2) = 275$) force a unique pluricanonical weight $v = (11m)^5$, giving $P_m(\widetilde{Y}) = 1$ ($\kappa(\widetilde{Y}) = 0$) and $P_m(\widetilde{Z}_1) = \mathbf{1}_{5 \mid m}$ ($\kappa(\widetilde{Z}_1) = 0$, $5 K_{\widetilde{Z}_1} \sim 0$). On the smooth locus of $Y$, $\tau_1$ has exactly $5$ isolated fixed points over $P_1$ ($c \in \{0, 11, 22, 33, 44\}$) with Reid–Tai ages $\frac{6}{5}, \frac{7}{5}, \frac{8}{5}, \frac{9}{5} > 1$ (strictly terminal singularities).
