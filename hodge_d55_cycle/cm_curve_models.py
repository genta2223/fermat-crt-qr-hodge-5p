"""Starter module for explicit CM elliptic curve E / H_{-55} and X_55^3 cycle extraction."""

from __future__ import annotations

import json
import math
from pathlib import Path

SPEC_PATH = Path(__file__).resolve().parent / "target_spec.json"


def load_target_spec() -> dict:
    with SPEC_PATH.open("r", encoding="utf-8") as f:
        return json.load(f)


def reduced_forms_disc_neg55() -> list[tuple[int, int, int]]:
    """Return the 4 reduced binary quadratic forms of discriminant D = -55."""
    D = -55
    forms = []
    for a in range(1, math.isqrt(-D // 3) + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a or ((abs(b) == a or a == c) and b < 0):
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                forms.append((a, b, c))
    return forms


if __name__ == "__main__":
    spec = load_target_spec()
    forms = reduced_forms_disc_neg55()
    print(f"Loaded target: {spec['variety']} -> {spec['parent_variety']} (alpha_1={spec['alpha_1']})")
    print(f"Cl(-55) reduced forms (h={len(forms)}): {forms}")
