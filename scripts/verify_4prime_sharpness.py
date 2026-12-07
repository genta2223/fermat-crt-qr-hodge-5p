#!/usr/bin/env python3
"""Independent exact-integer verification of the sharpness of 32 | h(-d) at (5, 11, 179, 191).

Scope of Verification:
  Zero external dependencies (Python 3 standard library only). Uses explicit
  `require(condition, message)` and `exact_div(num, den, context)` guards raising
  `VerificationError` (zero `assert` statements), ensuring identical behavior under
  both `python` and `python -O`.

  [EXACT INTEGER CHECK] (pure exact integer arithmetic, zero floating-point):
    1. Primality and tournament hypotheses for (q, p_1, p_2, p_3) = (5, 11, 179, 191):
       - Distinct primes with q ≡ 5 (mod 8) and p_j ≡ 3 (mod 4) for j = 1, 2, 3.
       - Quartic symbol pattern ((p_1/q)_4, (p_2/q)_4, (p_3/q)_4) = (+1, -1, +1).
       - Transitive tournament Legendre conditions (p_j / p_i) = +1 for 1 <= i < j <= 3.
    2. Method A (Reduced primitive positive-definite binary quadratic forms):
       - d = 5 * 11 * 179 * 191 = 1,880,395 (-d ≡ 1 mod 4, fundamental discriminant).
       - Exact class numbers h(-1,880,395) = 352 = 32 * 11 (so v_2(h(-d)) = 5 and 64 does not
         divide h(-d)) and h(-955) = 4, giving constituent Hodge level 352/16 + 4/4 = 23.
    3. Method B (Direct Dirichlet character sum over x = 1 .. d - 1):
       - Exact evaluation of -sum_{x=1}^{d-1} x * chi_{-d}(x) == 661,899,040 == 352 * d,
         independently confirming h(-1,880,395) = 352 via Dirichlet's class-number formula.
"""

from __future__ import annotations

import math
import sys


class VerificationError(RuntimeError):
    """Raised when any exact arithmetic check fails."""


def require(condition: bool, message: str) -> None:
    """Optimization-safe verification guard (active under both `python` and `python -O`)."""
    if not condition:
        raise VerificationError(message)


def exact_div(numerator: int, denominator: int, context: str) -> int:
    """Return numerator // denominator after verifying exact integer divisibility."""
    require(denominator != 0, f"Zero denominator in {context}")
    require(
        numerator % denominator == 0,
        f"Exact divisibility failed in {context}: {numerator} % {denominator} != 0",
    )
    return numerator // denominator


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    limit = math.isqrt(n)
    for f in range(3, limit + 1, 2):
        if n % f == 0:
            return False
    return True


def legendre_symbol(a: int, p: int) -> int:
    r = a % p
    if r == 0:
        return 0
    exp = exact_div(p - 1, 2, f"(p-1)/2 for p={p}")
    val = pow(r, exp, p)
    if val == 1:
        return 1
    require(val == p - 1, f"Unexpected Euler criterion value {val} mod p={p}")
    return -1


def class_number_neg_disc(D: int) -> int:
    """Exact class number h(D) for negative fundamental discriminant D < -4 via reduced forms."""
    require(D < -4 and (D % 4) in (0, 1), f"Invalid fundamental negative discriminant D={D}")
    abs_d = -D
    h = 0
    a = 1
    while 3 * a * a <= abs_d:
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = exact_div(num, 4 * a, f"(b^2 - D)/(4a) for D={D}, a={a}, b={b}")
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                h += 1
        a += 1
    return h


def dirichlet_character_weighted_sum(q: int, p1: int, p2: int, p3: int) -> int:
    """Compute -sum_{x=1}^{d-1} x * chi_{-d}(x) directly over all 1 <= x <= d - 1."""
    d = q * p1 * p2 * p3
    leg_q = [legendre_symbol(r, q) for r in range(q)]
    leg_p1 = [legendre_symbol(r, p1) for r in range(p1)]
    leg_p2 = [legendre_symbol(r, p2) for r in range(p2)]
    leg_p3 = [legendre_symbol(r, p3) for r in range(p3)]

    total_sum = 0
    rq, r1, r2, r3 = 1, 1, 1, 1
    for x in range(1, d):
        lq = leg_q[rq]
        if lq != 0:
            l1 = leg_p1[r1]
            if l1 != 0:
                l2 = leg_p2[r2]
                if l2 != 0:
                    l3 = leg_p3[r3]
                    if l3 != 0:
                        total_sum += x * (lq * l1 * l2 * l3)
        rq += 1
        if rq == q:
            rq = 0
        r1 += 1
        if r1 == p1:
            r1 = 0
        r2 += 1
        if r2 == p2:
            r2 = 0
        r3 += 1
        if r3 == p3:
            r3 = 0

    return -total_sum


def main() -> int:
    q, p1, p2, p3 = 5, 11, 179, 191
    primes = (q, p1, p2, p3)
    require(len(set(primes)) == 4 and all(is_prime(r) for r in primes), f"Primality failed for {primes}")
    require(q % 8 == 5, f"q={q} not ≡ 5 (mod 8)")
    require(all(p % 4 == 3 for p in (p1, p2, p3)), f"p_j not ≡ 3 (mod 4) in {(p1, p2, p3)}")

    exp4 = exact_div(q - 1, 4, "(q-1)/4")
    require(
        pow(p1 % q, exp4, q) == 1
        and pow(p2 % q, exp4, q) == q - 1
        and pow(p3 % q, exp4, q) == 1,
        "Quartic symbol pattern ((p1/q)_4, (p2/q)_4, (p3/q)_4) != (+1, -1, +1)",
    )
    require(
        legendre_symbol(p2, p1) == 1
        and legendre_symbol(p3, p1) == 1
        and legendre_symbol(p3, p2) == 1,
        "Transitive tournament Legendre conditions (p_j / p_i) = +1 failed",
    )

    d = q * p1 * p2 * p3
    require(d == 1_880_395, f"Unexpected d={d}")
    require((-d) % 4 == 1, f"-d={-d} not ≡ 1 (mod 4)")

    m = exact_div((q - 1) * (p1 - 1) * (p2 - 1) * (p3 - 1), 32, "slice size m")
    require(m == 42_275, f"Unexpected slice size m={m}")

    # Method A: Reduced binary quadratic forms
    h_d = class_number_neg_disc(-d)
    h_qp3 = class_number_neg_disc(-(q * p3))
    require(q * p3 == 955 and h_qp3 == 4, f"Expected h(-955) == 4, got {h_qp3}")
    require(h_d == 352, f"Expected h(-1880395) == 352, got {h_d}")
    require(h_d == 32 * 11 and h_d % 32 == 0 and h_d % 64 != 0, f"2-adic valuation check failed for h={h_d}")

    level_alpha0 = exact_div(h_d, 16, "h(-d)/16") + exact_div(h_qp3, 4, "h(-qp3)/4")
    require(level_alpha0 == 23, f"Expected level(alpha_0) == 23, got {level_alpha0}")

    # Method B: Direct Dirichlet character sum -sum_{x=1}^{d-1} x * chi_{-d}(x) == d * h(-d)
    neg_char_sum = dirichlet_character_weighted_sum(q, p1, p2, p3)
    require(
        neg_char_sum == 661_899_040 and neg_char_sum == 352 * d,
        f"Dirichlet character sum mismatch: {neg_char_sum} != 661899040 (= 352 * {d})",
    )
    h_dirichlet = exact_div(neg_char_sum, d, "-sum(x*chi)/d")
    require(h_dirichlet == h_d, f"Method A ({h_d}) != Method B ({h_dirichlet})")

    print(
        f"[EXACT INTEGER CHECK PASSED] Tuple (5, 11, 179, 191) (d = {d}, m = {m}): "
        f"all tournament & quartic hypotheses verified."
    )
    print(
        f"[EXACT INTEGER CHECK PASSED] Method A (reduced binary quadratic forms): "
        f"h(-{d}) = {h_d} = 32 * 11 (v_2 = 5, 64 does not divide h(-d)), h(-955) = {h_qp3}, "
        f"level(alpha_0) = {level_alpha0}."
    )
    print(
        f"[EXACT INTEGER CHECK PASSED] Method B (Dirichlet character sum): "
        f"-sum_{{x=1}}^{{d-1}} x * chi_{{-d}}(x) = {neg_char_sum} = {h_dirichlet} * {d}."
    )
    print("FINAL VERDICT: 4-PRIME 32-DIVISIBILITY SHARPNESS VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
