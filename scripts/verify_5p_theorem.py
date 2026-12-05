#!/usr/bin/env python3
"""Finite-range independent verification script for the 5p CRT-QR Fermat data (p < 1000).

Scope of Verification:
  This zero-dependency script (Python 3 standard library only) performs finite-range
  computational checks for the 21 primes p < 1000 satisfying p ≡ 11 (mod 20) (d = 5p)
  and discrete character / lattice / Reid-Tai weight checks at d = 55 (m = 1..10).
  It does NOT by itself prove general theorems for p > 1000 or scheme-theoretic
  algebro-geometric identifications beyond the explicit finite arithmetic, lattice,
  and numerical consistency checks executed below.

  All checks use an explicit `require(cond, msg)` guard raising `VerificationError`
  (zero `assert` statements), ensuring identical behavior under `python -O`.
  Results are strictly separated into two verification tiers:

  [EXACT INTEGER CHECK] (pure exact integer / rational arithmetic, zero floating-point):
    - Claim A (p < 1000, 21 primes): |eta_{5p}| == p - 1, exact divisibility `% (5p) == 0`,
      and sum_{a in eta_{5p}} (u*a mod 5p) == 5p*(p-1)/2 for all u in (Z/5pZ)*.
    - Claim B (p < 1000, 21 primes): Strict distinction between
        (i)  exponent MULTISET orbit (coordinate permutations identified): size 8,
             stabilizer {u : u ≡ 1 (mod 5), (u/p) = +1} of order (p-1)/2; and
        (ii) ORDERED Fermat character tuple orbit: size 4*(p-1) (40 for p = 11),
             trivial stabilizer {1}.
    - Claim C (p < 1000, 21 primes): Exact rank-1 CRT indicator factorization on
      Z/5Z x Z/pZ, w_{5p,1}(eta_{5p}) == 1, AND explicit enumeration of ALL standard
      lattice generators g in G_std(5p) = <D_{5p}, S_5, S_p>_Z confirming
      w_{5p,1}(g) ≡ 0 (mod 2) on every generator, hence eta_{5p} not in G_std(5p).
    - Claim D & Claim F (p < 1000, 21 primes): CRT join partition eta_{5p} = alpha_1 + alpha_2,
      exact divisibility by 5p, complementarity q_u(alpha_1) + q_u(alpha_2) == (p-1)/2,
      quadratic character dependence q_u(alpha_1) in {q_+(p), q_-(p)} via chi_{-5p}(u),
      Delta_q(p) == h(-5p)/4, and sum_{x=1}^{5p-1} x*chi_{-5p}(x) == 8*S(1) - 4*C == -5p*h(-5p).
    - d = 55 Discrete Character, Quotient Orbit, & Reid-Tai Weight Checks:
      0 inductive splits in B_{55}; 0/504 single-curve C_{55} character matches;
      40/40 unit character match on the 3-curve tree {(1,16,38),(17,26,12),(43,31,36)};
      4 character combinations u in {1,2,4,8} on Y x Y; 0/10 pure-(1,1) splits among
      C_{55} x X_{55}^2 decompositions; F_ell root counts of H_{-55}(x) mod ell;
      character-orbit Hodge counts (0,5,5,0) and order-4 cycle 1->3->4->2->1 on Z_1;
      congruence 2*a_r + 3*a_{r+2} ≡ 0 (mod 55) (det = 275), exhaustive integer junior
      inequality solutions for m = 1..10, and rational Reid-Tai ages 6/5, 7/5, 8/5, 9/5 > 1.

  [NUMERICAL CHECK (float64 / 80-dps)] (floating-point evaluations with explicit tolerances):
    - float64 `cmath` Gauss/Jacobi sums J(eta_{55})/ell^4 against mu_{10} (tol = 1e-11)
      and J(alpha_1)/ell against mu_{10} * O_{Q(sqrt(-55))} (tol = 1e-6) for split primes ell.
    - 80-dps `decimal` q-expansion evaluation of j(tau) at the 4 reduced forms of
      discriminant -55 against the integer coefficients of H_{-55}(x) (tol = 1e-45).
"""

from __future__ import annotations

import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import json
import math
import sys
from itertools import combinations
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
CERT_PATH = REPO_ROOT / "paper" / "claims_A_to_F_certificate.txt"

EXPECTED_H_NEG55_COEFFS = [
    1,
    13136684625,
    -20948398473375,
    172576736359017890625,
    -18577989025032784359375,
]


class VerificationError(RuntimeError):
    """Raised when any exact or numerical verification check fails."""


def require(condition: bool, message: str) -> None:
    """Optimization-safe verification guard (active even under `python -O`)."""
    if not condition:
        raise VerificationError(message)


def exact_div(numerator: int, denominator: int, context: str) -> int:
    """Return numerator // denominator after verifying exact divisibility."""
    require(denominator != 0, f"Zero denominator in {context}")
    require(
        numerator % denominator == 0,
        f"Exact divisibility failed in {context}: {numerator} % {denominator} != 0",
    )
    return numerator // denominator


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    for f in range(3, math.isqrt(n) + 1, 2):
        if n % f == 0:
            return False
    return True


def primitive_root(ell: int) -> int:
    phi = ell - 1
    n = phi
    factors = []
    f = 2
    while f * f <= n:
        if n % f == 0:
            factors.append(f)
            while n % f == 0:
                n //= f
        f += 1
    if n > 1:
        factors.append(n)
    for g in range(2, ell):
        if all(pow(g, exact_div(phi, q, f"phi/{q} for ell={ell}"), ell) != 1 for q in factors):
            return g
    raise VerificationError(f"No primitive root found for ell={ell}")


def legendre_5(x: int) -> int:
    r = x % 5
    if r == 0:
        return 0
    return 1 if r in (1, 4) else -1


def legendre_p(x: int, p: int) -> int:
    r = x % p
    if r == 0:
        return 0
    exp = exact_div(p - 1, 2, f"(p-1)/2 for p={p}")
    return 1 if pow(r, exp, p) == 1 else -1


def chi_neg_5p(x: int, p: int) -> int:
    return legendre_5(x) * legendre_p(x, p)


def class_number_neg_disc(D: int) -> int:
    require(D < 0 and (D % 4) in (0, 1), f"Invalid negative discriminant D={D}")
    absD = -D
    h = 0
    a = 1
    while 3 * a * a <= absD:
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = exact_div(num, 4 * a, f"(b^2 - D)/(4a) for D={D}, a={a}, b={b}")
            if c < a or ((abs(b) == a or a == c) and b < 0):
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                h += 1
        a += 1
    return h


def enumerate_g_std_generators_5p(p: int) -> tuple[list[tuple[int, ...]], dict[str, int]]:
    """Enumerate all standard generators g in D_{5p} U S_5 U S_p for odd degree d = 5p."""
    d = 5 * p
    require(d % 2 == 1, f"Expected odd d = 5p, got {d}")
    gens: list[tuple[int, ...]] = []

    # 1. Involution/complement pairs D_d: (a, d - a) for a = 1 .. (d-1)/2
    half_d = exact_div(d - 1, 2, f"(d-1)/2 for d={d}")
    n_D = 0
    for a in range(1, half_d + 1):
        gens.append((a, d - a))
        n_D += 1

    # 2. Prime factor q = 5 (step = p): ((x + k*p) mod d for k=0..4) + ((-5x) mod d,)
    n_S5 = 0
    for x in range(1, d):
        tup5 = tuple(((x + k * p) % d for k in range(5))) + ((-5 * x) % d,)
        if all(t != 0 for t in tup5):
            gens.append(tup5)
            n_S5 += 1

    # 3. Prime factor q = p (step = 5): ((x + 5*k) mod d for k=0..p-1) + ((-p*x) mod d,)
    n_Sp = 0
    for x in range(1, d):
        tupp = tuple(((x + 5 * k) % d for k in range(p))) + ((-p * x) % d,)
        if all(t != 0 for t in tupp):
            gens.append(tupp)
            n_Sp += 1

    require(n_D == half_d, f"Unexpected |D_d|={n_D} at d={d}")
    require(n_S5 == 5 * (p - 1), f"Unexpected raw |S_5|={n_S5} at d={d}")
    require(n_Sp == 4 * p, f"Unexpected raw |S_p|={n_Sp} at d={d}")
    return gens, {"D_d": n_D, "S_5": n_S5, "S_p": n_Sp, "total": len(gens)}


def jacobi_sum_float64(exponents: tuple[int, ...] | list[int], d: int, ell: int) -> complex:
    """[NUMERICAL CHECK (float64)] Approximate Gauss/Jacobi sum in double-precision complex."""
    g = primitive_root(ell)
    dlog = [0] * ell
    cur = 1
    for e in range(ell - 1):
        dlog[cur] = e
        cur = (cur * g) % ell
    zd = [cmath.exp(2j * math.pi * k / d) for k in range(d)]
    zl = [cmath.exp(2j * math.pi * x / ell) for x in range(ell)]
    prod_gauss = 1.0 + 0.0j
    for a in exponents:
        gs = sum(zd[(a * dlog[x]) % d] * zl[x] for x in range(1, ell))
        prod_gauss *= gs
    return prod_gauss / ell


def match_quadratic_int_55_float64(z: complex, tol: float = 1e-6) -> tuple[dict | None, float]:
    """[NUMERICAL CHECK (float64)] Match z * zeta_10^{-k} against (A + B*sqrt(-55))/2."""
    best_err = float("inf")
    for k in range(10):
        w = z * cmath.exp(-2j * math.pi * k / 10)
        A = round(2 * w.real)
        B = round(2 * w.imag / math.sqrt(55))
        err = abs(w - (A + 1j * B * math.sqrt(55)) / 2)
        if err < best_err:
            best_err = err
        if err < tol:
            norm_num = A * A + 55 * B * B
            norm_val = exact_div(norm_num, 4, f"quadratic norm (A^2+55B^2)/4 for A={A}, B={B}")
            return {"k_mu10": k, "A": A, "B": B, "norm": norm_val}, err
    return None, best_err


def compute_hilbert_class_poly_neg55_80dps() -> tuple[list[int], Decimal]:
    """[NUMERICAL CHECK (80-dps decimal)] Evaluate prod (x - j(tau_i)) at 85-digit precision."""
    getcontext().prec = 85

    def dec_atan_inv(m: int) -> Decimal:
        m2 = m * m
        term = Decimal(1) / Decimal(m)
        total = term
        k = 1
        while True:
            term = -term / Decimal(m2)
            step = term / Decimal(2 * k + 1)
            if abs(step) < Decimal("1e-83"):
                break
            total += step
            k += 1
        return total

    pi_dec = Decimal(4) * (Decimal(4) * dec_atan_inv(5) - dec_atan_inv(239))
    sqrt55 = Decimal(55).sqrt()

    def dec_cos_sin(theta: Decimal) -> tuple[Decimal, Decimal]:
        two_pi = Decimal(2) * pi_dec
        k_wrap = int((theta / two_pi).to_integral_value())
        x = theta - Decimal(k_wrap) * two_pi
        x2 = x * x
        c_term = Decimal(1)
        c_sum = c_term
        n = 1
        while True:
            c_term = -c_term * x2 / Decimal((2 * n - 1) * (2 * n))
            if abs(c_term) < Decimal("1e-83"):
                break
            c_sum += c_term
            n += 1
        s_term = x
        s_sum = s_term
        n = 1
        while True:
            s_term = -s_term * x2 / Decimal((2 * n) * (2 * n + 1))
            if abs(s_term) < Decimal("1e-83"):
                break
            s_sum += s_term
            n += 1
        return c_sum, s_sum

    def c_add(z: tuple[Decimal, Decimal], w: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
        return (z[0] + w[0], z[1] + w[1])

    def c_sub(z: tuple[Decimal, Decimal], w: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
        return (z[0] - w[0], z[1] - w[1])

    def c_mul(z: tuple[Decimal, Decimal], w: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
        return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])

    def c_div(z: tuple[Decimal, Decimal], w: tuple[Decimal, Decimal]) -> tuple[Decimal, Decimal]:
        denom = w[0] * w[0] + w[1] * w[1]
        return ((z[0] * w[0] + z[1] * w[1]) / denom, (z[1] * w[0] - z[0] * w[1]) / denom)

    def c_pow(z: tuple[Decimal, Decimal], exp: int) -> tuple[Decimal, Decimal]:
        res = (Decimal(1), Decimal(0))
        base = z
        e = exp
        while e > 0:
            if e & 1:
                res = c_mul(res, base)
            base = c_mul(base, base)
            e >>= 1
        return res

    forms_55 = [(1, 1, 14), (2, -1, 7), (2, 1, 7), (4, 3, 4)]
    sigma3 = [0] + [sum(div ** 3 for div in range(1, n + 1) if n % div == 0) for n in range(1, 95)]

    j_roots: list[tuple[Decimal, Decimal]] = []
    for a, b, _c in forms_55:
        mag = (-pi_dec * sqrt55 / Decimal(a)).exp()
        ang = -pi_dec * Decimal(b) / Decimal(a)
        cs, sn = dec_cos_sin(ang)
        q = (mag * cs, mag * sn)

        e4 = (Decimal(1), Decimal(0))
        prod_eta = (Decimal(1), Decimal(0))
        q_n = (Decimal(1), Decimal(0))
        for n in range(1, 95):
            q_n = c_mul(q_n, q)
            if abs(q_n[0]) + abs(q_n[1]) < Decimal("1e-82"):
                break
            c240 = Decimal(240 * sigma3[n])
            e4 = (e4[0] + c240 * q_n[0], e4[1] + c240 * q_n[1])
            prod_eta = c_mul(prod_eta, (Decimal(1) - q_n[0], -q_n[1]))

        delta = c_mul(q, c_pow(prod_eta, 24))
        j_val = c_div(c_pow(e4, 3), delta)
        j_roots.append(j_val)

    poly = [(Decimal(1), Decimal(0))]
    for root in j_roots:
        nxt = [(Decimal(0), Decimal(0)) for _ in range(len(poly) + 1)]
        for i, coeff in enumerate(poly):
            nxt[i] = c_add(nxt[i], coeff)
            nxt[i + 1] = c_sub(nxt[i + 1], c_mul(coeff, root))
        poly = nxt

    rounded_ints = [int(c[0].to_integral_value()) for c in poly]
    max_err = max((abs(c[0] - Decimal(r)) + abs(c[1])) for c, r in zip(poly, rounded_ints))
    return rounded_ints, max_err


def verify_checksums() -> list[str]:
    checksum_file = DATA_DIR / "CHECKSUMS.sha256"
    require(checksum_file.exists(), f"Missing checksum manifest: {checksum_file}")
    lines_out = []
    for raw in checksum_file.read_text(encoding="utf-8").splitlines():
        raw = raw.strip()
        if not raw:
            continue
        expected_hash, rel_path = raw.split(None, 1)
        rel_path = rel_path.lstrip("*").strip()
        target_path = DATA_DIR / rel_path
        require(target_path.exists(), f"Missing archived file listed in CHECKSUMS.sha256: {rel_path}")
        actual_hash = sha256_file(target_path)
        require(
            actual_hash == expected_hash,
            f"SHA-256 mismatch for {rel_path}: {actual_hash} != {expected_hash}",
        )
        lines_out.append(f"  [SHA-256 OK] {rel_path} ({actual_hash[:16]}...)")
    require(len(lines_out) > 0, "CHECKSUMS.sha256 contained zero file entries")
    return lines_out


def verify_d55_exact_geometry(
    geom1_data: dict,
    geom3_data: dict,
    geom4_data: dict,
    geom5_data: dict,
    exact_lines: list[str],
) -> None:
    """Run all pure-integer / exact-rational checks at d = 55."""
    d55 = 55
    units55 = [u for u in range(1, d55) if math.gcd(u, d55) == 1]
    require(len(units55) == 40, f"Expected 40 units mod 55, got {len(units55)}")

    eta55 = tuple(geom1_data["d55"]["eta55"])
    alpha1_55 = tuple(geom1_data["d55"]["crt_join_alpha1"])
    alpha2_55 = tuple(geom1_data["d55"]["crt_join_alpha2"])
    require(alpha1_55 == (1, 16, 26, 31, 36), f"Unexpected alpha1_55: {alpha1_55}")
    require(alpha2_55 == (12, 27, 37, 42, 47), f"Unexpected alpha2_55: {alpha2_55}")
    require(
        tuple(sorted((12 * x) % d55 for x in alpha1_55)) == alpha2_55,
        "12 * alpha_1 != alpha_2 mod 55",
    )

    # 1. Absence of inductive Hodge splits in B_55
    ind_splits_55 = 0
    for k in (3, 5):
        target_sub = exact_div(d55 * (k + 1), 2, f"B_55 inductive target for k={k}")
        for sub in combinations(eta55, k):
            s = sum(sub) % d55
            if s == 0:
                continue
            cand = list(sub) + [(d55 - s) % d55]
            if all(sum((u * x) % d55 for x in cand) == target_sub for u in units55):
                ind_splits_55 += 1
    require(
        ind_splits_55 == 0 and geom1_data["d55"]["inductive_B55_splits"] == 0,
        f"Expected 0 inductive B_55 splits, got {ind_splits_55}",
    )

    # 2. Single Fermat curve C_55 character-signature scan (0/504)
    a1_q55 = [
        exact_div(sum((u * x) % d55 for x in alpha1_55), d55, f"q_u(alpha_1) at d=55, u={u}")
        for u in units55
    ]
    sig_a1 = tuple(1 if q == 2 else 0 for q in a1_q55)
    sig_a1_bar = tuple(1 - b for b in sig_a1)
    c55_matches = 0
    c55_scanned = 0
    for a in range(1, d55):
        for b in range(a, d55):
            c = (-a - b) % d55
            if c < b or c == 0:
                continue
            c55_scanned += 1
            sig_tr = tuple(1 if sum((u * x) % d55 for x in (a, b, c)) == d55 else 0 for u in units55)
            if sig_tr in (sig_a1, sig_a1_bar):
                c55_matches += 1
    require(
        c55_scanned == 504 and c55_matches == 0,
        f"Unexpected C_55 character scan result: {c55_matches}/{c55_scanned}",
    )

    # 3. Shioda-Katsura 3-curve character sum match across all 40 units of (Z/55Z)*
    triples_a1 = [tuple(t) for t in geom1_data["d55"]["c55_3_alpha1_triples"]]
    require(
        triples_a1 == [(1, 16, 38), (17, 26, 12), (43, 31, 36)],
        f"Unexpected C_55^3 triples: {triples_a1}",
    )
    for tr in triples_a1:
        require(sum(tr) % d55 == 0, f"Triple sum not divisible by 55: {tr}")
    for idx, u in enumerate(units55):
        n10 = sum(1 for tr in triples_a1 if sum((u * x) % d55 for x in tr) == d55)
        require(n10 == 4 - a1_q55[idx], f"C_55^3 unit mismatch at u={u}")

    # 4. Geometry Step 3 (Exact part): 4 character combinations on Y x Y & 10 C_55 x X_55^2 splits
    a_ord = (1, 16, 36, 26, 31)
    cosets: dict[tuple[int, int], list[int]] = {}
    for u in units55:
        if chi_neg_5p(u, 11) == 1:
            cosets.setdefault((u % 5, legendre_p(u, 11)), []).append(u)
    require(len(cosets) == 4, f"Expected 4 Stab(Phi) cosets, got {len(cosets)}")

    w_supp55 = {x for x in range(1, d55) if (x % 5) in (1, 4) and (x % 11) in (1, 10)}
    endo_recomputed = []
    for key, us in sorted(cosets.items()):
        u_rep = us[0]
        neg_u = (-u_rep) % d55
        beta = sorted((neg_u * x) % d55 for x in a_ord)
        comb = sorted(list(a_ord) + beta)
        in_b55 = all(sum((v * x) % d55 for x in comb) == 5 * d55 for v in units55)
        require(in_b55, f"Combined character for u={u_rep} failed B_55 check")
        w_val = sum(1 for x in comb if x in w_supp55) % 2
        endo_recomputed.append((list(key), u_rep, neg_u, in_b55, w_val, comb))

    archived_endos = [
        (r["coset"], r["u"], r["neg_u"], r["in_B55"], r["w_55_1"], r["combined"])
        for r in geom3_data["Y_x_Y_four_endomorphisms"]
    ]
    require(endo_recomputed == archived_endos, "Mismatch in Y x Y 4 character combinations")
    require(sum(1 for r in endo_recomputed if r[4] == 1) == 2, "Expected 2 combinations with w_{55,1}=1")

    splits_recomputed = []
    for pair in combinations(a_ord, 2):
        rest = [x for x in a_ord if x not in pair]
        s = sum(pair) % d55
        gamma = [pair[0], pair[1], (d55 - s) % d55]
        beta = [s, rest[0], rest[1], rest[2]]
        b_vals = [
            exact_div(sum((u * x) % d55 for x in beta), d55, f"C_55xX_55^2 beta sum at u={u}")
            for u in units55
        ]
        c20, c11, c02 = b_vals.count(1), b_vals.count(2), b_vals.count(3)
        require(c11 < 40 and c20 >= 4 and c02 >= 4, f"Unexpected pure-(1,1) split: {beta}")
        splits_recomputed.append({"gamma": gamma, "beta": beta, "h20": c20, "h11": c11, "h02": c02})
    require(len(splits_recomputed) == 10, f"Expected 10 splits, got {len(splits_recomputed)}")
    require(splits_recomputed == geom3_data["C55_x_X55_2_splits"], "C_55 x X_55^2 split table mismatch")

    # Exact F_ell root counts of archived integer polynomial H_{-55}(x) mod ell
    require(
        [int(c) for c in geom3_data["H_neg55_exact_coeffs"]] == EXPECTED_H_NEG55_COEFFS,
        "Archived H_{-55}(x) integer coefficients mismatch",
    )
    hc = EXPECTED_H_NEG55_COEFFS
    mod_root_summary = []
    for ell, expected_roots in ((331, 0), (661, 4), (881, 4), (991, 0), (1321, 4)):
        n_roots = sum(
            1
            for x in range(ell)
            if ((((hc[0] * x + hc[1]) % ell * x + hc[2]) % ell * x + hc[3]) % ell * x + hc[4]) % ell == 0
        )
        require(
            n_roots == expected_roots,
            f"H_{{-55}}(x) mod {ell} root count {n_roots} != {expected_roots}",
        )
        mod_root_summary.append(f"ell={ell}:{n_roots}roots")

    # 5. Geometry Step 4: Character-orbit counts for Z_r = Y / <tau o deck^{11r}> & 4-cycle on Z_1
    require(
        tuple((31 * x) % d55 for x in a_ord) == (31, 1, 16, 36, 26),
        "31 * a_ord failed cyclic shift check mod 55",
    )
    require((31 * 11) % d55 == 11, "Commutation 31 * 11 ≡ 11 (mod 55) failed")

    visited: set[int] = set()
    orbits: list[list[int]] = []
    for k in range(1, d55):
        if k in visited:
            continue
        orb, cur = [], k
        while cur not in visited:
            visited.add(cur)
            orb.append(cur)
            cur = (31 * cur) % d55
        orbits.append(orb)

    for r in range(5):
        h = {1: 0, 2: 0, 3: 0, 4: 0}
        by_g = {"1": 0, "5": 0, "11": 0}
        for orb in orbits:
            g = math.gcd(orb[0], d55)
            q = exact_div(sum((orb[0] * x) % d55 for x in a_ord), d55, f"Z_{r} orbit q at k={orb[0]}")
            if len(orb) == 5:
                h[q] += 1
                by_g[str(g)] += 1
            else:
                m_mult = exact_div(orb[0], 11, f"singleton orbit multiple of 11 at k={orb[0]}")
                if (r * m_mult) % 5 == 0:
                    h[q] += 1
                    by_g[str(g)] += 1
        rec_zr = geom4_data["quotients_Z0_to_Z4"][f"Z_{r}"]
        require(rec_zr["hodge_diamond_row3"] == [h[1], h[2], h[3], h[4]], f"Z_{r} Hodge row mismatch")
        require(rec_zr["dim_H3_prim"] == sum(h.values()), f"Z_{r} dim mismatch")
        require(rec_zr["by_gcd"] == by_g, f"Z_{r} gcd split mismatch")

    require(geom4_data["quotients_Z0_to_Z4"]["Z_0"]["hodge_diamond_row3"] == [1, 6, 6, 1], "Z_0 != (1,6,6,1)")
    require(geom4_data["quotients_Z0_to_Z4"]["Z_1"]["hodge_diamond_row3"] == [0, 5, 5, 0], "Z_1 != (0,5,5,0)")

    len5_orbits = [orb for orb in orbits if len(orb) == 5]
    require(len(len5_orbits) == 10 and len(geom4_data["Z1_10dim_orbits"]) == 10, "Expected 10 length-5 orbits")
    for orb, rec in zip(len5_orbits, geom4_data["Z1_10dim_orbits"]):
        k0 = orb[0]
        require(rec["orbit"] == orb and rec["delta5_eig_exp"] == (k0 % 5), f"Orbit mismatch at k={k0}")
        require(all((x % 5) == (k0 % 5) for x in orb), f"Mod-5 eigenvalue non-constant on {orb}")

    eta55_perm = {m: (8 * m) % 5 for m in (1, 2, 3, 4)}
    require(eta55_perm == {1: 3, 3: 4, 4: 2, 2: 1}, f"Unexpected u=8 eigenspace map: {eta55_perm}")
    cycle_trace = [1]
    while len(cycle_trace) < 4:
        cycle_trace.append(eta55_perm[cycle_trace[-1]])
    require(
        cycle_trace == [1, 3, 4, 2] and eta55_perm[cycle_trace[-1]] == 1,
        f"u=8 failed 4-cycle check: {cycle_trace}",
    )

    # 6. Geometry Step 5: 2a_r + 3a_{r+2} ≡ 0 (mod 55), Reid-Tai junior inequalities (m=1..10), & ages > 1
    for r in range(5):
        require(
            (2 * a_ord[r] + 3 * a_ord[(r + 2) % 5]) % d55 == 0,
            f"Congruence 2a_r + 3a_{{r+2}} ≡ 0 (mod 55) failed at r={r}",
        )
    det_circulant = 2 ** 5 + 3 ** 5
    require(det_circulant == 275, f"Expected det(2I+3P^2)=275, got {det_circulant}")

    junior_constraints = []
    for i, j, k_idx in combinations(range(5), 3):
        ai, aj, ak = a_ord[i], a_ord[j], a_ord[k_idx]
        inv_ak = pow(ak, -1, d55)
        juns = []
        for mi in range(d55):
            for mj in range(d55 - mi):
                mk = (-(ai * mi + aj * mj) * inv_ak) % d55
                if (mi or mj or mk) and (mi + mj + mk < d55):
                    juns.append((mi, mj, mk))
        require(len(juns) == 475, f"Expected 475 junior vectors at ({i},{j},{k_idx}), got {len(juns)}")
        junior_constraints.append(((i, j, k_idx), juns))

    def gen_compositions(budget: int, parts: int):
        if parts == 1:
            yield (budget,)
            return
        for x in range(budget + 1):
            for rest in gen_compositions(budget - x, parts - 1):
                yield (x,) + rest

    for m in range(1, 11):
        surv_Y = []
        for k in range(d55):
            rem = [(k * ai) % d55 for ai in a_ord]
            rem_quot = exact_div(sum(rem), d55, f"sum(rem)/55 at m={m}, k={k}")
            q_min = [max(0, (m - rem[r] + d55 - 1) // d55) for r in range(5)]
            budget = m - rem_quot - sum(q_min)
            if budget < 0:
                continue
            for dq in gen_compositions(budget, 5):
                v = tuple(rem[r] + d55 * (q_min[r] + dq[r]) for r in range(5))
                if any(2 * v[r] + 3 * v[(r + 2) % 5] < d55 * m for r in range(5)):
                    continue
                ok = True
                for (i, j, k_idx), juns in junior_constraints:
                    vi, vj, vk = v[i], v[j], v[k_idx]
                    for mi, mj, mk in juns:
                        if mi * vi + mj * vj + mk * vk < d55 * m:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    surv_Y.append((k, v))
        p_Y = len(surv_Y)
        p_Z1 = sum(1 for k, v in surv_Y if len(set(v)) == 1 and (k % 5 == 0))
        require(
            p_Y == 1 and surv_Y[0][1] == (11 * m,) * 5,
            f"Plurigenera Y_tilde check failed at m={m}: {surv_Y}",
        )
        require(
            p_Z1 == (1 if m % 5 == 0 else 0),
            f"Plurigenera Z_1_tilde check failed at m={m}: {p_Z1}",
        )
        rec_m = geom5_data["plurigenera_m1_to_10"][m - 1]
        require(
            rec_m == {"m": m, "P_m_Y_tilde": 1, "P_m_Z1_tilde": (1 if m % 5 == 0 else 0), "unique_v": [11 * m] * 5},
            f"Archived plurigenus record mismatch at m={m}",
        )

    for s in (1, 2, 3, 4):
        fc = [c for c in range(d55) if (30 * c - 11 * (s - 1)) % d55 == 0]
        require(fc == geom5_data["tau1_fixed_points_on_Y"][f"P_{s}"], f"Fixed point mismatch over P_{s}")
    require(geom5_data["tau1_fixed_points_on_Y"]["P_1"] == [0, 11, 22, 33, 44], "Unexpected P_1 fixed locus")
    require(
        all(len(geom5_data["tau1_fixed_points_on_Y"][f"P_{s}"]) == 0 for s in (2, 3, 4)),
        "Expected empty fixed locus over P_2, P_3, P_4",
    )

    ages_frac = []
    for k in (1, 2, 3, 4):
        weights = [(k * e) % 5 for e in (1, 2, 3)]
        age_f = Fraction(sum(weights), 5)
        require(age_f > 1, f"Reid-Tai age <= 1 at power k={k}: {age_f}")
        ages_frac.append(age_f)
    require(
        ages_frac == [Fraction(6, 5), Fraction(7, 5), Fraction(8, 5), Fraction(9, 5)],
        f"Unexpected Reid-Tai rational ages: {ages_frac}",
    )

    exact_lines.extend([
        "----------------------------------------------------------------------------------------",
        "1B. [EXACT INTEGER CHECK] d = 55 DISCRETE CHARACTER, ORBIT, & REID-TAI WEIGHT CHECKS",
        "----------------------------------------------------------------------------------------",
        f"  [EXACT INT] Inductive splits in B_55              : {ind_splits_55} [OK]",
        f"  [EXACT INT] CRT Join partition mod 55             : {list(alpha1_55)} + {list(alpha2_55)} (12*a1 == a2) [OK]",
        f"  [EXACT INT] Single curve C_55 character scan      : {c55_matches}/{c55_scanned} matches [OK]",
        f"  [EXACT INT] C_55^3 triple character sum match     : {triples_a1} (40/40 units) [OK]",
        "  [EXACT INT] Y x Y 4 character combinations        : u in {1, 2, 4, 8} in B_55; w_{55,1}=1 for u in {2, 8} [OK]",
        "  [EXACT INT] C_55 x X_55^2 10 character splits     : 0/10 pure-(1,1) factors (max 32/40 units) [OK]",
        f"  [EXACT INT] H_{{-55}}(x) mod ell F_ell root counts  : {', '.join(mod_root_summary)} [OK]",
        "  [EXACT INT] Z_0 vs Z_1 character-orbit Hodge row3 : Z_0=(1,6,6,1) vs Z_1=(0,5,5,0) (10 length-5 orbits) [OK]",
        "  [EXACT INT] u=8 (eta_55) eigenspace permutation   : 4-cycle 1 -> 3 -> 4 -> 2 -> 1 mod 5 [OK]",
        f"  [EXACT INT] Junior weight system (m = 1..10)      : 2a_r+3a_{{r+2}}≡0 (mod 55), det={det_circulant}; unique v=(11m)^5, P_m(Z1~)=1_{{5|m}} [OK]",
        "  [EXACT INT] Fixed-point congruences & rational age: P_1=[0,11,22,33,44], P_2..4=[]; ages=6/5, 7/5, 8/5, 9/5 > 1 [OK]",
        "",
    ])


def verify_d55_numerical_checks(
    step5_data: dict,
    geom1_data: dict,
    geom2_data: dict,
    geom3_data: dict,
    num_lines: list[str],
) -> None:
    """Run all floating-point / multiprecision numerical consistency checks with explicit tolerances."""
    d55 = 55
    eta55 = tuple(geom1_data["d55"]["eta55"])
    alpha1_55 = tuple(geom1_data["d55"]["crt_join_alpha1"])

    # 1. float64 Jacobi sum J(eta_55) / ell^4 against mu_10 (tol = 1e-11)
    mu10 = [cmath.exp(2j * math.pi * k / 10) for k in range(10)]
    mu10_summary = []
    max_mu10_err = 0.0
    for rec in step5_data["d55_jacobi_mu10"]:
        ell = rec["ell"]
        ratio = jacobi_sum_float64(eta55, d55, ell) / (ell ** 4)
        errs = [abs(ratio - z) for z in mu10]
        k_best = min(range(10), key=lambda k: errs[k])
        err_val = errs[k_best]
        max_mu10_err = max(max_mu10_err, err_val)
        require(
            k_best == rec["mu10_power"] and err_val < 1e-11,
            f"[NUMERICAL float64] J(eta_55)/ell^4 check failed at ell={ell}: k={k_best}, err={err_val}",
        )
        mu10_summary.append(f"ell={ell}:zeta_10^{k_best}(err={err_val:.2e})")

    # 2. float64 Jacobi sum J(alpha_1) / ell against mu_10 * O_{Q(sqrt(-55))} (tol = 1e-6)
    frob_summary = []
    max_frob_err = 0.0
    for rec in geom2_data["frob_jacobi_cl55"]:
        ell = rec["l"]
        val = jacobi_sum_float64(alpha1_55, d55, ell) / ell
        m1, err1 = match_quadratic_int_55_float64(val, tol=1e-6)
        m2, err2 = match_quadratic_int_55_float64(val ** 2, tol=1e-6)
        ord_cl = 1 if m1 is not None else (2 if m2 is not None else None)
        require(ord_cl == rec["cl_order"], f"[NUMERICAL float64] Order mismatch at ell={ell}: {ord_cl}")
        if m1 is not None:
            require(m1 == rec["m1"] and m1["norm"] == ell, f"[NUMERICAL float64] m1 mismatch at ell={ell}")
            max_frob_err = max(max_frob_err, err1)
        require(m2 is not None and m2 == rec["m2"] and m2["norm"] == ell * ell, f"[NUMERICAL float64] m2 mismatch at ell={ell}")
        max_frob_err = max(max_frob_err, err2)
        frob_summary.append(f"ell={ell}(ord={ord_cl})")

    # 3. 80-dps decimal q-expansion check of H_{-55}(x) (tol = 1e-45)
    h_coeffs, h_max_err = compute_hilbert_class_poly_neg55_80dps()
    require(
        h_coeffs == EXPECTED_H_NEG55_COEFFS and [str(c) for c in h_coeffs] == geom3_data["H_neg55_exact_coeffs"],
        f"[NUMERICAL 80-dps] Rounded H_{{-55}}(x) coefficients mismatch: {h_coeffs}",
    )
    require(
        h_max_err < Decimal("1e-45"),
        f"[NUMERICAL 80-dps] H_{{-55}}(x) rounding residual {h_max_err} >= 1e-45",
    )

    num_lines.extend([
        "========================================================================================",
        "PART II — [NUMERICAL CHECK (float64 / 80-dps)] APPROXIMATE CONSISTENCY CHECKS",
        "========================================================================================",
        f"  [NUMERICAL float64] J(eta_55)/ell^4 vs mu_10 (tol=1e-11, max_err={max_mu10_err:.2e}):",
        f"    {', '.join(mu10_summary)} [OK]",
        f"  [NUMERICAL float64] J(alpha_1)/ell vs mu_10*O_{{Q(sqrt(-55))}} (tol=1e-6, max_err={max_frob_err:.2e}):",
        f"    {', '.join(frob_summary)} [OK]",
        f"  [NUMERICAL 80-dps]  j(tau) q-expansion product vs integer H_{{-55}}(x) (tol=1e-45, max_err={h_max_err:.2e}):",
        f"    coeffs = {h_coeffs} [OK]",
        "",
    ])


def main() -> int:
    step5_data = json.loads((DATA_DIR / "step5_5p_infinite_family_p1000.json").read_text(encoding="utf-8"))
    geom1_data = json.loads((DATA_DIR / "geom1_d55_d33_shioda_katsura.json").read_text(encoding="utf-8"))
    geom2_data = json.loads((DATA_DIR / "geom2_d55_cm_descent_and_class_number.json").read_text(encoding="utf-8"))
    geom3_data = json.loads((DATA_DIR / "geom3_d55_Y_endomorphisms_and_H55.json").read_text(encoding="utf-8"))
    geom4_data = json.loads((DATA_DIR / "geom4_d55_Z1_pure_level1_quotient.json").read_text(encoding="utf-8"))
    geom5_data = json.loads((DATA_DIR / "geom5_d55_kodaira_reid_tai.json").read_text(encoding="utf-8"))

    checksum_lines = verify_checksums()

    primes = [p for p in range(11, 1000) if is_prime(p) and p % 20 == 11]
    require(len(primes) == 21, f"Expected 21 primes p < 1000 with p ≡ 11 (mod 20), got {len(primes)}")

    step5_by_p = {r["p"]: r for r in step5_data["records"]}
    geom2_by_p = {r["p"]: r for r in geom2_data["hodge_level_class_number_21primes"]}

    lines = [
        "========================================================================================",
        "FINITE-RANGE INDEPENDENT VERIFICATION REPORT: 5p CRT-QR FERMAT DATA (21 PRIMES p < 1000)",
        "========================================================================================",
        f"Python Runtime     : {sys.version.split()[0]} (assert-free `require()` guards; python -O invariant)",
        f"Data Directory     : {DATA_DIR.relative_to(REPO_ROOT)}",
        "Verification Scope : Finite range p < 1000 with p ≡ 11 (mod 20) (21 primes) and d = 55",
        "                     discrete character/lattice/weight checks (m = 1..10).",
        "Artifact Checksums :",
        *checksum_lines,
        "",
        "========================================================================================",
        "PART I — [EXACT INTEGER CHECK] PURE INTEGER & RATIONAL ARITHMETIC VERIFICATION",
        "========================================================================================",
        "1A. [EXACT INTEGER CHECK] CLAIMS A-D & F ACROSS ALL 21 PRIMES p < 1000 (p ≡ 11 mod 20)",
        "    Note on Claim B Orbit Conventions:",
        "      * mset_orb = 8      : (Z/5pZ)*-orbit of exponent MULTISET (coordinate permutations identified),",
        "                            with multiset stabilizer {u ≡ 1 mod 5, (u/p)=+1} of order (p-1)/2",
        "                            (corresponding to subfield Q(zeta_5, sqrt(-p)) of Q(zeta_{5p})).",
        "      * ord_orb  = 4(p-1) : (Z/5pZ)*-orbit of ORDERED Fermat character tuple (trivial stabilizer {1}).",
        "----------------------------------------------------------------------------------------",
        "  p   |   d  | len | mset_orb | ord_orb | mset_stab | G_std_even | q+  q-  dq | h(-5p) | sum x*chi == 8S(1)-4C == -5p*h",
        "------+------+-----+----------+---------+-----------+------------+------------+--------+--------------------------------",
    ]

    h4_primes = []
    total_gstd_checked = 0

    for p in primes:
        d = 5 * p
        half_p_minus_1 = exact_div(p - 1, 2, f"(p-1)/2 at p={p}")
        qrs = sorted({(k * k) % p for k in range(1, p)})
        require(len(qrs) == half_p_minus_1, f"Expected {half_p_minus_1} QRs mod {p}, got {len(qrs)}")

        eta = tuple(sorted(x for x in range(1, d) if (x % 5) in (1, 2) and (x % p) in qrs))
        L = len(eta)
        require(L == p - 1, f"Explicit length check failed at p={p}: len(eta)={L} != {p - 1}")
        require(L % 2 == 0, f"Expected even length L at p={p}, got {L}")

        units = [u for u in range(1, d) if math.gcd(u, d) == 1]
        require(len(units) == 4 * (p - 1), f"Expected 4*(p-1) units mod {d}, got {len(units)}")

        # Claim A: Parry-Shioda sum & exact divisibility by 5p
        target = exact_div(d * L, 2, f"5p*|eta|/2 at p={p}")
        expected_mid_deg = exact_div(p - 3, 2, f"(p-3)/2 at p={p}")
        for u in units:
            s_u = sum((u * a) % d for a in eta)
            require(s_u == target, f"Claim A failed at p={p}, u={u}: {s_u} != {target}")
            q_u_eta = exact_div(s_u, d, f"Stickelberger sum / (5p) at p={p}, u={u}")
            require(q_u_eta - 1 == expected_mid_deg, f"Middle degree mismatch at p={p}, u={u}")

        # Claim B: Distinguish multiset orbit (size 8) vs ordered tuple orbit (size 4*(p-1))
        multiset_orbit = {tuple(sorted((u * a) % d for a in eta)) for u in units}
        multiset_stab = {u for u in units if tuple(sorted((u * a) % d for a in eta)) == eta}
        expected_multiset_stab = {u for u in units if (u % 5) == 1 and legendre_p(u, p) == 1}
        require(len(multiset_orbit) == 8, f"Claim B multiset orbit != 8 at p={p}: {len(multiset_orbit)}")
        require(
            multiset_stab == expected_multiset_stab and len(multiset_stab) == half_p_minus_1,
            f"Claim B multiset stabilizer mismatch at p={p}",
        )

        ordered_orbit = {tuple((u * a) % d for a in eta) for u in units}
        ordered_stab = {u for u in units if tuple((u * a) % d for a in eta) == eta}
        require(
            len(ordered_orbit) == 4 * (p - 1) and ordered_stab == {1},
            f"Claim B ordered tuple orbit mismatch at p={p}: len={len(ordered_orbit)}, stab={ordered_stab}",
        )

        # Claim C: CRT rank-1 indicator, w_{5p,1}(eta) == 1, AND w_{5p,1}(g) ≡ 0 (mod 2) for ALL g in G_std(5p)
        u5_ind = [1 if i in (1, 2) else 0 for i in range(5)]
        vp_ind = [1 if j in qrs else 0 for j in range(p)]
        for x in range(1, d):
            require(
                (1 if x in eta else 0) == u5_ind[x % 5] * vp_ind[x % p],
                f"Claim C rank-1 outer product failed at p={p}, x={x}",
            )
        w_supp = {x for x in range(1, d) if (x % 5) in (1, 4) and (x % p) in (1, p - 1)}
        require(len(w_supp) == 4, f"Expected |W_{{5p,1}}|=4 at p={p}, got {len(w_supp)}")
        w_eta = sum(1 for a in eta if a in w_supp)
        require(w_eta == 1, f"Claim C w_{{5p,1}}(eta) != 1 at p={p}: {w_eta}")

        g_std_gens, g_counts = enumerate_g_std_generators_5p(p)
        for g_tup in g_std_gens:
            w_g = sum(1 for t in g_tup if t in w_supp)
            require(
                w_g % 2 == 0,
                f"Claim C failed: generator {g_tup} in G_std({d}) has odd parity w={w_g}",
            )
        total_gstd_checked += g_counts["total"]

        # Claim D: CRT join partition, exact divisibility by 5p, quadratic descent, & Delta_q(p) == h(-5p)/4
        alpha1 = tuple(sorted(x for x in eta if x % 5 == 1))
        alpha2 = tuple(sorted(x for x in eta if x % 5 == 2))
        require(
            len(alpha1) == half_p_minus_1 and len(alpha2) == half_p_minus_1,
            f"Unexpected join component sizes at p={p}",
        )
        S1 = sum(alpha1)
        S2 = sum(alpha2)
        _ = exact_div(S1, d, f"sum(alpha_1) divisibility by 5p at p={p}")
        _ = exact_div(S2, d, f"sum(alpha_2) divisibility by 5p at p={p}")
        r2 = next(u for u in units if u % 5 == 2 and u % p == 1)
        require(
            tuple(sorted((r2 * x) % d for x in alpha1)) == alpha2,
            f"r2 * alpha_1 != alpha_2 at p={p}",
        )

        S_neg1 = sum(((d - 1) * x) % d for x in alpha1)
        q_plus = exact_div(S1, d, f"q_+(p) = S(1)/(5p) at p={p}")
        q_minus = exact_div(S_neg1, d, f"q_-(p) = S(-1)/(5p) at p={p}")
        delta_q = q_minus - q_plus
        h_val = class_number_neg_disc(-d)
        require(
            h_val % 4 == 0 and exact_div(h_val, 4, f"h(-5p)/4 at p={p}") == delta_q,
            f"Claim D failed at p={p}: delta_q={delta_q}, h(-5p)={h_val}",
        )
        if h_val == 4:
            h4_primes.append(p)

        for u in units:
            q1 = exact_div(sum((u * x) % d for x in alpha1), d, f"q_u(alpha_1) at p={p}, u={u}")
            q2 = exact_div(sum((u * x) % d for x in alpha2), d, f"q_u(alpha_2) at p={p}, u={u}")
            require(q1 + q2 == half_p_minus_1, f"Complementarity failed at p={p}, u={u}")
            expected_q1 = q_plus if chi_neg_5p(u, p) == 1 else q_minus
            require(q1 == expected_q1, f"Quadratic character descent failed at p={p}, u={u}")

        # Claim F: Dirichlet character sum identity
        C_val = exact_div(d * (p - 1), 2, f"C = 5p*(p-1)/2 at p={p}")
        lhs = sum(x * chi_neg_5p(x, p) for x in range(1, d))
        mid = 8 * S1 - 4 * C_val
        rhs = -d * h_val
        require(
            lhs == mid == rhs,
            f"Claim F failed at p={p}: lhs={lhs}, 8S(1)-4C={mid}, -5p*h={rhs}",
        )

        # Cross-check against archived JSON records
        require(
            step5_by_p[p]
            == {
                "p": p,
                "d": d,
                "length": L,
                "variety_dim": L - 2,
                "orbit_length": 8,
                "stab_order": half_p_minus_1,
            },
            f"Archived step5 JSON mismatch at p={p}",
        )
        require(
            geom2_by_p[p]
            == {
                "p": p,
                "d": d,
                "q_plus": q_plus,
                "q_minus": q_minus,
                "delta_q": delta_q,
                "h_neg_5p": h_val,
                "exact_match": True,
            },
            f"Archived geom2 JSON mismatch at p={p}",
        )

        g_str = f"{g_counts['total']}/{g_counts['total']}"
        lines.append(
            f"  {p:3d} | {d:4d} | {L:3d} |    8     |  {len(ordered_orbit):4d}   |   {len(multiset_stab):4d}    | "
            f"{g_str:>10s} | {q_plus:3d} {q_minus:3d} {delta_q:2d} |   {h_val:2d}   | "
            f"{lhs:8d} == {mid:8d} == {rhs:8d} [OK]"
        )

    lines.append(
        "------+------+-----+----------+---------+-----------+------------+------------+--------+--------------------------------"
    )
    lines.append(
        f"  [EXACT INT] Standard generator parity check across 21 primes: {total_gstd_checked}/{total_gstd_checked} generator instances (counted with cyclic repetitions) satisfy w_{{5p,1}}(g) ≡ 0 (mod 2) [OK]"
    )
    lines.append("")

    # Part I-B: Exact d = 55 checks
    verify_d55_exact_geometry(geom1_data, geom3_data, geom4_data, geom5_data, lines)

    # Part II: Numerical checks (explicitly separated)
    verify_d55_numerical_checks(step5_data, geom1_data, geom2_data, geom3_data, lines)

    lines.extend([
        "========================================================================================",
        "SUMMARY OF FINITE-RANGE VERIFICATION (p < 1000, 21 PRIMES & d = 55)",
        "========================================================================================",
        "  [EXACT INTEGER CHECK] Claim A (|eta|=p-1, %5p==0, Parry-Shioda, 21/21 primes) : PASSED",
        "  [EXACT INTEGER CHECK] Claim B (mset_orb=8 vs ord_orb=4(p-1), 21/21 primes)    : PASSED",
        f"  [EXACT INTEGER CHECK] Claim C (Rank-1, w(eta)=1, {total_gstd_checked} generator instances (counted with cyclic repetitions) even, 21/21) : PASSED",
        f"  [EXACT INTEGER CHECK] Claim D (Join, chi_{{-5p}} descent, dq=h/4, 21/21 primes) : PASSED (h=4: {h4_primes})",
        "  [EXACT INTEGER CHECK] Claim F (sum x*chi == 8S(1)-4C == -5p*h, 21/21 primes)  : PASSED",
        "  [EXACT INTEGER CHECK] d=55 Discrete Character, Z_1 Orbit & Reid-Tai (m=1..10) : PASSED",
        "  [NUMERICAL CHECK]     d=55 float64 Jacobi Sums & 80-dps H_{-55}(x) q-Series   : PASSED",
        "========================================================================================",
        "FINAL VERDICT: ALL PASSED",
        "========================================================================================",
    ])

    report = "\n".join(lines) + "\n"
    CERT_PATH.write_text(report, encoding="utf-8", newline="\n")
    print(report)
    print(f"[Execution Mode Check: __debug__={__debug__}, Certificate Updated: {CERT_PATH.relative_to(REPO_ROOT)}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
