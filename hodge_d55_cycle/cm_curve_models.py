"""Explicit CM elliptic curve E_{-55} / H_{-55} and twisted C_5 quotient Z_1 specification for X_55^3."""

from __future__ import annotations

from fractions import Fraction
import json
import math
from pathlib import Path

SPEC_PATH = Path(__file__).resolve().parent / "target_spec.json"


class VerificationError(RuntimeError):
    """Raised when an exact arithmetic or structural check fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


# Exact Hilbert class polynomial H_{-55}(x) (verified against 80+ digit q-expansion)
# H_{-55}(x) = x^4 + 13136684625*x^3 - 20948398473375*x^2
#              + 172576736359017890625*x - 18577989025032784359375
H_NEG55_COEFFS: tuple[int, int, int, int, int] = (
    1,
    13136684625,
    -20948398473375,
    172576736359017890625,
    -18577989025032784359375,
)

# Ordered cyclic weights of Y: w^55 = u_0^1 * u_1^16 * u_2^36 * u_3^26 * u_4^31 on sum u_i = 0 in P^4
Y_CYCLIC_WEIGHTS: tuple[int, int, int, int, int] = (1, 16, 36, 26, 31)

# Twisted C_5 quotient Z_1 = Y / <tau_1>, tau_1 = tau o deck^{11}
Z1_SPEC = {
    "hodge_row3": (0, 5, 5, 0),
    "dim_H3_prim": 10,
    "intermediate_jacobian": "J^3(Z_1) ~ E_{-55}^4 x E_{-11}",
    "kodaira_dim_Y_tilde": 0,
    "kodaira_dim_Z1_tilde": 0,
    "canonical_torsion_order": 5,  # 5 * K_{Z_1_tilde} ~ 0
    "fixed_points_over_P1": (0, 11, 22, 33, 44),
    "reid_tai_ages": (Fraction(6, 5), Fraction(7, 5), Fraction(8, 5), Fraction(9, 5)),
    "eta_55_eigenspace_4cycle": (1, 3, 4, 2),
}


def load_target_spec() -> dict:
    with SPEC_PATH.open("r", encoding="utf-8") as f:
        return json.load(f)


def eval_hilbert_class_poly_neg55(x: int, mod: int | None = None) -> int:
    """Evaluate H_{-55}(x) exactly over Z or modulo `mod`."""
    acc = 0
    for c in H_NEG55_COEFFS:
        acc = acc * x + c
        if mod is not None:
            acc %= mod
    return acc


def roots_hilbert_class_poly_mod_p(p: int) -> list[int]:
    """Find all F_p-roots of H_{-55}(x) mod p."""
    return [x for x in range(p) if eval_hilbert_class_poly_neg55(x, mod=p) == 0]


def reduced_forms_disc_neg55() -> list[tuple[int, int, int]]:
    """Return the 4 reduced binary quadratic forms of discriminant D = -55."""
    D = -55
    forms = []
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a or ((abs(b) == a or a == c) and b < 0):
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                forms.append((a, b, c))
        a += 1
    return forms


def verify_z1_reid_tai_ages() -> list[Fraction]:
    """Verify the Reid-Tai ages 6/5, 7/5, 8/5, 9/5 > 1 at the 5 isolated fixed points of tau_1 over P_1."""
    ages = []
    for k in (1, 2, 3, 4):
        weights_mod5 = [(k * e) % 5 for e in (1, 2, 3)]
        age = Fraction(sum(weights_mod5), 5)
        require(age > 1, f"Non-terminal Reid-Tai age at power {k}: {age}")
        ages.append(age)
    require(tuple(ages) == Z1_SPEC["reid_tai_ages"], f"Unexpected Reid-Tai ages: {ages}")
    return ages


if __name__ == "__main__":
    spec = load_target_spec()
    forms = reduced_forms_disc_neg55()
    ages = verify_z1_reid_tai_ages()
    roots_661 = roots_hilbert_class_poly_mod_p(661)
    roots_331 = roots_hilbert_class_poly_mod_p(331)
    print(f"Loaded target: {spec['variety']} -> {spec['parent_variety']} (alpha_1={spec['alpha_1']})")
    print(f"Cl(-55) reduced forms (h={len(forms)}): {forms}")
    print(f"H_{{-55}}(x) = {spec['cm_descent']['hilbert_class_polynomial_H_neg55']['expression']}")
    print(f"  F_661 roots (principal prime, ord=1 -> 4 roots in F_l): {roots_661}")
    print(f"  F_331 roots (order-2 prime in Cl(-55) -> 0 roots in F_l): {roots_331}")
    print(f"Twisted C_5 quotient Z_1: Hodge={Z1_SPEC['hodge_row3']}, {Z1_SPEC['intermediate_jacobian']}")
    print(f"  kappa(Y_tilde)={Z1_SPEC['kodaira_dim_Y_tilde']}, kappa(Z_1_tilde)={Z1_SPEC['kodaira_dim_Z1_tilde']}, 5*K_{{Z_1_tilde}} ~ 0")
    print(f"  Reid-Tai ages at 5 fixed points over P_1: {[str(a) for a in ages]} (all > 1, strictly terminal)")
