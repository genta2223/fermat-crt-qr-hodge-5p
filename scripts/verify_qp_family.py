#!/usr/bin/env python3
"""Independent exact-integer verification suite for the (q, p) and 4-prime CRT-QR families.

Scope of Verification:
  Zero external dependencies (Python 3 standard library only). Uses explicit
  `require(condition, message)` and `exact_div(num, den, context)` guards raising
  `VerificationError` (zero `assert` statements), ensuring identical behavior under
  both `python` and `python -O`.

  [EXACT INTEGER CHECK] (pure exact integer arithmetic, zero floating-point):
    1. Doubly-infinite (q, p) CRT-QR scan (`experiments/frontier/frontier_qp_doubly_infinite_scan.json`,
       all 33 pairs):
       - Primality, q ≡ 5 (mod 8), p ≡ 3 (mod 4), p != q, and biquadratic symbol (p/q)_4 = 1
         (i.e. p^((q-1)/4) ≡ 1 (mod q)).
       - Canonical quartic-coset half-subset A_q = C_0 U C_1 subset (Z/qZ)* (with g_q minimal
         primitive root mod q), verifying |A_q| = (q-1)/2, A_q ∩ (-A_q) = empty, and multiplicity-free
         CRT-QR exponent set eta_{q,p} = {1 <= x < qp : (x mod q) in A_q, (x mod p) in QR_p}
         of cardinality L = (q-1)(p-1)/4.
       - Exact Parry-Shioda Hodge condition across all phi(qp) = (q-1)(p-1) units u in (Z/qpZ)*:
         sum_{a in eta} (u*a mod qp) == qp * L / 2 (with explicit `% 2 == 0` divisibility).
       - Multiset orbit size 8 (stabilizer order (q-1)(p-1)/8) and ordered tuple orbit size
         phi(qp) = (q-1)(p-1) (trivial ordered-tuple stabilizer {1}).
       - Odd parity w_{qp,1}(eta) == 1 and vanishing w_{qp,1}(g) ≡ 0 (mod 2) across every
         generator instance g in G_std(qp) = <D_{qp}, S_q, S_p>_Z.
       - Independent class number h(-qp) via reduced positive definite binary quadratic forms of
         fundamental discriminant D = -qp ≡ 1 (mod 4), two-valued C_0-slice quotient set
         {q_pos, q_neg} governed by chi_{-qp}, exact identity Delta_q = q_neg - q_pos = h(-qp)/4,
         strict oddness Delta_q ≡ 1 (mod 2), and h(-qp) ≡ 4 (mod 8).

    2. Quadruple-infinite 4-prime CRT-QR family (`experiments/frontier/frontier_4prime_crt_qr_family.json`,
       2 tuples (5, 11, 59, 71) and (5, 31, 59, 71)):
       - Primality, q ≡ 5 (mod 8), p_i ≡ 3 (mod 4), quadratic split (p_i/q) = +1 with quartic
         pattern ((p_1/q)_4, (p_2/q)_4, (p_3/q)_4) = (+1, -1, +1), and transitive tournament
         Legendre conditions (p_j / p_i) = +1 for 1 <= i < j <= 3.
       - Exact evaluation across all 32 coset representatives of (Z/dZ)* / Stab(alpha_1):
         Parry-Shioda Hodge condition on eta, exact divisibility of C_0-slice sums by d,
         4-valued biquadratic descent matching recorded `q_values_4`,
         `total_hodge_level = h(-d)/16 + h(-q*p_3)/4` (yielding 5 and 49),
         32 | h(-d) via independent binary quadratic form enumeration, and w_4(eta) == 1.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
FRONTIER_DIR = REPO_ROOT / "experiments" / "frontier"
CHECKSUMS_PATH = FRONTIER_DIR / "CHECKSUMS.sha256"
QP_JSON_PATH = FRONTIER_DIR / "frontier_qp_doubly_infinite_scan.json"
FOUR_PRIME_JSON_PATH = FRONTIER_DIR / "frontier_4prime_crt_qr_family.json"


class VerificationError(RuntimeError):
    """Raised when any exact arithmetic or integrity check fails."""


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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_frontier_checksums_subset(target_names: tuple[str, ...]) -> None:
    require(CHECKSUMS_PATH.is_file(), f"Missing checksum manifest: {CHECKSUMS_PATH}")
    manifest: dict[str, str] = {}
    for raw_line in CHECKSUMS_PATH.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split()
        require(len(parts) == 2, f"Malformed checksum line: {raw_line!r}")
        manifest[parts[1]] = parts[0]

    for fname in target_names:
        require(fname in manifest, f"{fname} missing from {CHECKSUMS_PATH}")
        fpath = FRONTIER_DIR / fname
        require(fpath.is_file(), f"Missing target file: {fpath}")
        actual = sha256_file(fpath)
        require(
            actual == manifest[fname],
            f"SHA-256 mismatch for {fname}: {actual} != {manifest[fname]}",
        )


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


def minimal_primitive_root_prime(q: int) -> int:
    require(is_prime(q) and q >= 3, f"Expected odd prime q, got {q}")
    phi = q - 1
    n = phi
    prime_factors: list[int] = []
    f = 2
    while f * f <= n:
        if n % f == 0:
            prime_factors.append(f)
            while n % f == 0:
                n //= f
        f += 1
    if n > 1:
        prime_factors.append(n)

    for g in range(2, q):
        if all(pow(g, exact_div(phi, pf, f"phi/{pf} for q={q}"), q) != 1 for pf in prime_factors):
            return g
    raise VerificationError(f"No primitive root found modulo prime q={q}")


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


def crt_pair(r_q: int, q: int, r_p: int, p: int) -> int:
    """Unique x in {0, ..., qp - 1} with x ≡ r_q (mod q) and x ≡ r_p (mod p)."""
    inv_q_mod_p = pow(q, -1, p)
    k = ((r_p - r_q) * inv_q_mod_p) % p
    return r_q + q * k


def crt_general(residues: tuple[int, ...], moduli: tuple[int, ...]) -> int:
    """Unique x in {0, ..., prod(moduli) - 1} solving x ≡ residues[i] (mod moduli[i])."""
    d = 1
    for m in moduli:
        d *= m
    total = 0
    for r, m in zip(residues, moduli):
        m_comp = exact_div(d, m, f"d/{m} in CRT")
        inv = pow(m_comp, -1, m)
        total = (total + r * m_comp * inv) % d
    return total


def quartic_cosets_mod_q(q: int) -> tuple[int, tuple[set[int], set[int], set[int], set[int]]]:
    """Return minimal primitive root g_q and quartic cyclotomic cosets (C_0, C_1, C_2, C_3) mod q."""
    require(q % 8 == 5 and is_prime(q), f"Expected prime q ≡ 5 (mod 8), got {q}")
    g_q = minimal_primitive_root_prime(q)
    m4 = exact_div(q - 1, 4, f"(q-1)/4 for q={q}")
    c0 = {pow(g_q, 4 * k, q) for k in range(m4)}
    c1 = {(g_q * x) % q for x in c0}
    c2 = {(g_q * x) % q for x in c1}
    c3 = {(g_q * x) % q for x in c2}
    require(len(c0) == m4 and len(c1) == m4 and len(c2) == m4 and len(c3) == m4, f"Bad coset sizes mod {q}")
    require(len(c0 | c1 | c2 | c3) == q - 1, f"Quartic cosets do not partition (Z/{q}Z)*")
    # Since q ≡ 5 (mod 8), (q-1)/2 ≡ 2 (mod 4), so -1 ≡ g_q^((q-1)/2) lies in C_2: -C_0 = C_2, -C_1 = C_3.
    require(({(-x) % q for x in c0} == c2) and ({(-x) % q for x in c1} == c3), f"-1 coset shift failed mod {q}")
    return g_q, (c0, c1, c2, c3)


def verify_g_std_vanishing_qp(q: int, p: int, w_support: set[int]) -> int:
    """Verify w_{qp,1}(g) ≡ 0 (mod 2) on all generators of G_std(qp) = <D_{qp}, S_q, S_p>_Z."""
    d = q * p
    half_d = exact_div(d - 1, 2, f"(d-1)/2 for d={d}")
    checked = 0

    # 1. Complementary pairs D_d = {(a, d - a)}
    for a in range(1, half_d + 1):
        w_val = ((1 if a in w_support else 0) + (1 if (d - a) in w_support else 0)) % 2
        require(w_val == 0, f"D_d generator ({a}, {d - a}) failed w_2 parity at d={d}")
        checked += 1

    # 2. Prime distribution generators S_q (step = p): sum_{k=0}^{q-1} [x + k*p] + [(-q*x) mod d]
    n_sq = 0
    for x in range(1, d):
        if (q * x) % d == 0:
            continue
        terms = [((x + k * p) % d) for k in range(q)] + [(-q * x) % d]
        require(all(t != 0 for t in terms), f"Zero residue in S_q generator at d={d}, x={x}")
        w_val = sum(1 for t in terms if t in w_support) % 2
        require(w_val == 0, f"S_q generator at x={x} failed w_2 parity at d={d}")
        n_sq += 1
        checked += 1
    require(n_sq == q * (p - 1), f"Unexpected |S_q|={n_sq} at d={d}")

    # 3. Prime distribution generators S_p (step = q): sum_{k=0}^{p-1} [x + k*q] + [(-p*x) mod d]
    n_sp = 0
    for x in range(1, d):
        if (p * x) % d == 0:
            continue
        terms = [((x + k * q) % d) for k in range(p)] + [(-p * x) % d]
        require(all(t != 0 for t in terms), f"Zero residue in S_p generator at d={d}, x={x}")
        w_val = sum(1 for t in terms if t in w_support) % 2
        require(w_val == 0, f"S_p generator at x={x} failed w_2 parity at d={d}")
        n_sp += 1
        checked += 1
    require(n_sp == (q - 1) * p, f"Unexpected |S_p|={n_sp} at d={d}")

    return checked


def verify_qp_doubly_infinite_family() -> tuple[int, int]:
    data = json.loads(QP_JSON_PATH.read_text(encoding="utf-8"))
    records = data["records"]
    require(len(records) == 33, f"Expected 33 (q, p) records, got {len(records)}")
    require(
        data["total_checked"] == 33 and data["total_passed"] == 33,
        "Header counts in frontier_qp_doubly_infinite_scan.json != 33",
    )

    coset_cache: dict[int, tuple[int, tuple[set[int], set[int], set[int], set[int]]]] = {}
    seen_pairs: set[tuple[int, int]] = set()
    total_g_std_generators = 0

    for idx, rec in enumerate(records, start=1):
        q = int(rec["q"])
        p = int(rec["p"])
        seen_pairs.add((q, p))
        d = q * p
        require(d == int(rec["d"]), f"Record {idx}: d mismatch ({d} != {rec['d']})")
        require(is_prime(q) and is_prime(p) and q != p, f"Record {idx}: non-distinct/non-prime ({q}, {p})")
        require(q % 8 == 5, f"Record {idx}: q={q} not ≡ 5 (mod 8)")
        require(p % 4 == 3, f"Record {idx}: p={p} not ≡ 3 (mod 4)")

        # Biquadratic reciprocity condition (p / q)_4 = 1
        exp4 = exact_div(q - 1, 4, f"(q-1)/4 for q={q}")
        require(pow(p % q, exp4, q) == 1, f"Record {idx}: biquadratic condition (p/q)_4 = 1 failed for ({q}, {p})")

        if q not in coset_cache:
            coset_cache[q] = quartic_cosets_mod_q(q)
        g_q, (c0, c1, c2, c3) = coset_cache[q]
        a_q = c0 | c1
        require(len(a_q) == exact_div(q - 1, 2, f"(q-1)/2 for q={q}"), f"Bad |A_q| for q={q}")

        qr_p = {pow(y, 2, p) for y in range(1, p)}
        require(len(qr_p) == exact_div(p - 1, 2, f"(p-1)/2 for p={p}"), f"Bad |QR_p| for p={p}")

        # Construct multiplicity-free eta_{q,p} and C_0 slice alpha_0 via CRT
        eta_list = sorted(crt_pair(rq, q, rp, p) for rq in a_q for rp in qr_p)
        alpha0_list = sorted(crt_pair(rq, q, rp, p) for rq in c0 for rp in qr_p)
        alpha1_list = sorted(crt_pair(rq, q, rp, p) for rq in c1 for rp in qr_p)

        L = exact_div((q - 1) * (p - 1), 4, f"L for ({q},{p})")
        require(L == int(rec["L"]), f"Record {idx}: L mismatch ({L} != {rec['L']})")
        require(len(eta_list) == L and len(set(eta_list)) == L, f"Record {idx}: eta not multiplicity-free of size {L}")
        require(all(1 <= x < d and math.gcd(x, d) == 1 for x in eta_list), f"Record {idx}: non-unit in eta")
        require(sorted(alpha0_list + alpha1_list) == eta_list, f"Record {idx}: C_0/C_1 partition mismatch")

        # Enumerate all phi(d) = (q-1)(p-1) units in (Z/dZ)*
        phi_d = (q - 1) * (p - 1)
        units = [crt_pair(uq, q, up, p) for uq in range(1, q) for up in range(1, p)]
        require(len(units) == phi_d, f"Record {idx}: unit count {len(units)} != {phi_d}")

        # Exact Parry-Shioda Hodge check across all phi(d) units
        target_sum = exact_div(d * L, 2, f"d*L/2 for ({q},{p})")
        mset_orbit: set[tuple[int, ...]] = set()
        stab_multiset_count = 0
        stab_ordered_count = 0
        eta_tuple = tuple(eta_list)

        q_vals_by_chi: dict[int, set[int]] = {1: set(), -1: set()}
        slice_len = exact_div(L, 2, f"L/2 for ({q},{p})")

        for u in units:
            scaled = tuple((u * x) % d for x in eta_tuple)
            require(sum(scaled) == target_sum, f"Record {idx}: Hodge sum failed at u={u} for ({q},{p})")
            if scaled == eta_tuple:
                stab_ordered_count += 1
            scaled_sorted = tuple(sorted(scaled))
            if scaled_sorted == eta_tuple:
                stab_multiset_count += 1
            mset_orbit.add(scaled_sorted)

            # C_0 slice sum & complementarity with C_1 slice
            s0 = sum((u * x) % d for x in alpha0_list)
            s1 = sum((u * x) % d for x in alpha1_list)
            q0 = exact_div(s0, d, f"C_0 slice sum / d at ({q},{p}), u={u}")
            q1 = exact_div(s1, d, f"C_1 slice sum / d at ({q},{p}), u={u}")
            require(q0 + q1 == slice_len, f"Record {idx}: slice complementarity {q0}+{q1} != {slice_len}")

            chi_u = legendre_symbol(u, q) * legendre_symbol(u, p)
            q_vals_by_chi[chi_u].add(q0)

        # Orbit cardinalities (multiset vs ordered tuple)
        expected_stab_mset = exact_div(phi_d, 8, f"phi(d)/8 for ({q},{p})")
        require(
            len(mset_orbit) == 8 and stab_multiset_count == expected_stab_mset and int(rec["mset_orb"]) == 8,
            f"Record {idx}: multiset orbit != 8 for ({q},{p})",
        )
        require(
            stab_ordered_count == 1,
            f"Record {idx}: ordered tuple stabilizer != 1 (ordered orbit != phi(qp)={phi_d}) for ({q},{p})",
        )

        # Parity functional w_{qp,1} supported on {x in (Z/qpZ)* : x ≡ ±1 (mod q), x ≡ ±1 (mod p)}
        w_support = {
            crt_pair(sq % q, q, sp % p, p)
            for sq in (1, -1)
            for sp in (1, -1)
        }
        require(len(w_support) == 4, f"Record {idx}: |w_support| != 4")
        w_eta = sum(1 for x in eta_list if x in w_support) % 2
        require(w_eta == 1 and int(rec["w_parity"]) == 1, f"Record {idx}: w_{{qp,1}}(eta) != 1 for ({q},{p})")
        total_g_std_generators += verify_g_std_vanishing_qp(q, p, w_support)

        # Class number h(-qp) via reduced binary quadratic forms (D = -qp ≡ 1 mod 4 since q ≡ 1, p ≡ 3 mod 4)
        require((-d) % 4 == 1, f"Record {idx}: -qp={-d} not ≡ 1 (mod 4)")
        h_qp = class_number_neg_disc(-d)
        require(h_qp == int(rec["h_qp"]), f"Record {idx}: h(-{d}) mismatch ({h_qp} != {rec['h_qp']})")
        require(h_qp % 8 == 4, f"Record {idx}: h(-{d})={h_qp} not ≡ 4 (mod 8)")

        require(
            len(q_vals_by_chi[1]) == 1 and len(q_vals_by_chi[-1]) == 1,
            f"Record {idx}: C_0 slice quotients not 2-valued by chi_{{-qp}}: {q_vals_by_chi}",
        )
        val_chi_plus = next(iter(q_vals_by_chi[1]))
        val_chi_minus = next(iter(q_vals_by_chi[-1]))
        require(
            8 * val_chi_plus == 4 * slice_len - h_qp,
            f"Record {idx}: signed class-number formula failed on chi=+1: 8*{val_chi_plus} != 4*{slice_len} - {h_qp}",
        )
        require(
            8 * val_chi_minus == 4 * slice_len + h_qp,
            f"Record {idx}: signed class-number formula failed on chi=-1: 8*{val_chi_minus} != 4*{slice_len} + {h_qp}",
        )
        q_pos = min(val_chi_plus, val_chi_minus)
        q_neg = max(val_chi_plus, val_chi_minus)
        dq = q_neg - q_pos
        expected_dq = exact_div(h_qp, 4, f"h(-{d})/4")
        require(
            q_pos == int(rec["q_pos"]) and q_neg == int(rec["q_neg"]) and dq == int(rec["dq"]),
            f"Record {idx}: (q_pos, q_neg, dq)=({q_pos},{q_neg},{dq}) != ({rec['q_pos']},{rec['q_neg']},{rec['dq']})",
        )
        require(dq == expected_dq and dq % 2 == 1, f"Record {idx}: dq={dq} != h/4={expected_dq} or even")
        require(bool(rec["ok_A"]) and bool(rec["odd_dq"]) and bool(rec["all_passed"]), f"Record {idx}: flags false")

    require(len(seen_pairs) == 33, f"Expected 33 distinct (q, p) pairs, got {len(seen_pairs)}")
    return len(records), total_g_std_generators


def verify_4prime_crt_qr_family() -> int:
    data = json.loads(FOUR_PRIME_JSON_PATH.read_text(encoding="utf-8"))
    results = data["results"]
    require(len(results) == 2, f"Expected 2 4-prime CRT-QR records, got {len(results)}")

    expected_tuples = [(5, 11, 59, 71), (5, 31, 59, 71)]
    expected_levels = [5, 49]

    for idx, (rec, exp_tup, exp_lvl) in enumerate(zip(results, expected_tuples, expected_levels), start=1):
        q = int(rec["q"])
        p1 = int(rec["p1"])
        p2 = int(rec["p2"])
        p3 = int(rec["p3"])
        require((q, p1, p2, p3) == exp_tup, f"4-prime record {idx}: tuple {(q, p1, p2, p3)} != {exp_tup}")

        primes = (q, p1, p2, p3)
        require(len(set(primes)) == 4 and all(is_prime(r) for r in primes), f"Non-distinct/non-prime in {primes}")
        require(q % 8 == 5 and all(p % 4 == 3 for p in (p1, p2, p3)), f"Congruence failure in {primes}")

        # Quadratic / quartic conditions mod q and transitive tournament (p_j / p_i) = +1 for 1 <= i < j <= 3
        exp4 = exact_div(q - 1, 4, f"(q-1)/4 for q={q}")
        for p in (p1, p2, p3):
            require(legendre_symbol(p, q) == 1, f"(p/q) != +1 for p={p}, q={q}")
        require(
            pow(p1 % q, exp4, q) == 1
            and pow(p2 % q, exp4, q) == q - 1
            and pow(p3 % q, exp4, q) == 1,
            f"Quartic symbol pattern ((p1/q)_4, (p2/q)_4, (p3/q)_4) != (+1, -1, +1) for {primes}",
        )
        require(
            legendre_symbol(p2, p1) == 1 and legendre_symbol(p3, p1) == 1 and legendre_symbol(p3, p2) == 1,
            f"Transitive tournament Legendre condition (p_j/p_i)=+1 failed for {(p1, p2, p3)}",
        )

        d = q * p1 * p2 * p3
        require(d == int(rec["d"]), f"d mismatch: {d} != {rec['d']}")
        m = exact_div((q - 1) * (p1 - 1) * (p2 - 1) * (p3 - 1), 32, f"m = |alpha_1| for d={d}")
        L = 2 * m
        require(m == int(rec["m"]) and L == int(rec["L"]), f"(m, L) mismatch at d={d}")

        _, (c0, c1, c2, c3) = quartic_cosets_mod_q(q)
        qr1 = sorted({pow(x, 2, p1) for x in range(1, p1)})
        qr2 = sorted({pow(x, 2, p2) for x in range(1, p2)})
        qr3 = sorted({pow(x, 2, p3) for x in range(1, p3)})

        # Construct alpha_1 = C_0 x QR_{p1} x QR_{p2} x QR_{p3} and alpha_2 = C_1 x QR_{p1} x QR_{p2} x QR_{p3}
        moduli = (q, p1, p2, p3)
        alpha1 = [
            crt_general((rq, r1, r2, r3), moduli)
            for rq in sorted(c0)
            for r1 in qr1
            for r2 in qr2
            for r3 in qr3
        ]
        alpha2 = [
            crt_general((rq, r1, r2, r3), moduli)
            for rq in sorted(c1)
            for r1 in qr1
            for r2 in qr2
            for r3 in qr3
        ]
        require(len(alpha1) == m and len(set(alpha1)) == m, f"alpha1 size/uniqueness mismatch at d={d}")
        require(len(alpha2) == m and len(set(alpha2)) == m, f"alpha2 size/uniqueness mismatch at d={d}")
        eta = alpha1 + alpha2
        require(len(set(eta)) == L, f"eta not multiplicity-free at d={d}")

        # Parity w_4(eta): support is {x in (Z/dZ)* : x ≡ ±1 (mod q) and x ≡ ±1 (mod p_i) for i=1,2,3}
        w4_support = {
            crt_general((sq % q, s1 % p1, s2 % p2, s3 % p3), moduli)
            for sq, s1, s2, s3 in itertools.product((1, -1), repeat=4)
        }
        require(len(w4_support) == 16, f"|w4_support| != 16 at d={d}")
        w4_eta = sum(1 for x in eta if x in w4_support) % 2
        require(w4_eta == 1 and int(rec["w4_parity"]) == 1, f"w_4(eta) != 1 at d={d}")

        # Pick 32 coset representatives of (Z/dZ)* / Stab(alpha_1):
        # 4 quartic cosets mod q x 2 Legendre signs mod p1 x 2 mod p2 x 2 mod p3 = 32 cosets
        q_coset_reps = [min(c0), min(c1), min(c2), min(c3)]
        nqr1 = next(x for x in range(1, p1) if legendre_symbol(x, p1) == -1)
        nqr2 = next(x for x in range(1, p2) if legendre_symbol(x, p2) == -1)
        nqr3 = next(x for x in range(1, p3) if legendre_symbol(x, p3) == -1)

        coset_reps_32 = [
            crt_general((rq, r1, r2, r3), moduli)
            for rq in q_coset_reps
            for r1 in (1, nqr1)
            for r2 in (1, nqr2)
            for r3 in (1, nqr3)
        ]
        require(len(coset_reps_32) == 32, f"Expected 32 coset reps at d={d}")

        # Independent binary quadratic form class numbers for D = -d (≡ 1 mod 4) and D_sub = -q*p3 (≡ 1 mod 4)
        require((-d) % 4 == 1, f"-d={-d} not ≡ 1 (mod 4)")
        h_all = class_number_neg_disc(-d)
        h_qp3 = class_number_neg_disc(-(q * p3))

        require(h_all == int(rec["h_all"]), f"h(-{d}) mismatch: {h_all} != {rec['h_all']}")
        require(h_qp3 == int(rec["h_qp3"]), f"h(-{q * p3}) mismatch: {h_qp3} != {rec['h_qp3']}")
        require(h_all % 32 == 0 and bool(rec["div_by_32"]), f"32 does not divide h(-{d})={h_all}")

        # Since every element of Stab(alpha_1) permutes alpha_1 and alpha_2 as sets,
        # sum_{x in alpha_r} (u*x mod d) is strictly constant on each of the 32 cosets!
        target_eta_sum = exact_div(d * L, 2, f"d*L/2 at d={d}")
        q_alpha1_by_biquad: dict[str, set[int]] = {"--": set(), "-+": set(), "+-": set(), "++": set()}

        for u in coset_reps_32:
            s_a1 = sum((u * x) % d for x in alpha1)
            s_a2 = sum((u * x) % d for x in alpha2)
            require(s_a1 + s_a2 == target_eta_sum, f"Parry-Shioda failed on coset u={u} at d={d}")
            q_a1 = exact_div(s_a1, d, f"sum(u*alpha1)/d at u={u}, d={d}")
            q_a2 = exact_div(s_a2, d, f"sum(u*alpha2)/d at u={u}, d={d}")
            require(q_a1 + q_a2 == m, f"Slice complementarity failed at u={u}, d={d}")

            chi_d_u = (
                legendre_symbol(u, q)
                * legendre_symbol(u, p1)
                * legendre_symbol(u, p2)
                * legendre_symbol(u, p3)
            )
            chi_qp3_u = legendre_symbol(u, q) * legendre_symbol(u, p3)
            require(
                32 * q_a1 == 16 * m - h_all * chi_d_u - 4 * h_qp3 * chi_qp3_u,
                f"32-coset signed class-number formula failed at d={d}, u={u}: "
                f"32*{q_a1} != 16*{m} - {h_all}*({chi_d_u}) - 4*{h_qp3}*({chi_qp3_u})",
            )
            key = ("+" if chi_d_u == 1 else "-") + ("+" if chi_qp3_u == 1 else "-")
            q_alpha1_by_biquad[key].add(q_a1)

        # Verify 4-valued biquadratic descent matching recorded `q_values_4`
        recorded_q4 = {k: int(v) for k, v in rec["q_values_4"].items()}
        recomputed_q4: dict[str, int] = {}
        for key in ("--", "-+", "+-", "++"):
            require(
                len(q_alpha1_by_biquad[key]) == 1,
                f"q_u(alpha_1) not constant on biquadratic sector {key} at d={d}: {q_alpha1_by_biquad[key]}",
            )
            recomputed_q4[key] = next(iter(q_alpha1_by_biquad[key]))
        require(recomputed_q4 == recorded_q4, f"q_values_4 mismatch at d={d}: {recomputed_q4} != {recorded_q4}")

        dq_all = exact_div(h_all, 16, f"h(-{d})/16")
        dq_qp3 = exact_div(h_qp3, 4, f"h(-{q * p3})/4")
        total_hodge_level = dq_all + dq_qp3
        observed_spread = max(recomputed_q4.values()) - min(recomputed_q4.values())

        require(dq_all == int(rec["dq_all"]) and dq_all == int(rec["dq_full_conductor_component"]), "dq_all mismatch")
        require(dq_qp3 == int(rec["dq_qp3"]) and dq_qp3 == int(rec["dq_lower_conductor_component"]), "dq_qp3 mismatch")
        require(
            total_hodge_level == exp_lvl
            and total_hodge_level == int(rec["total_hodge_level"])
            and observed_spread == total_hodge_level,
            f"total_hodge_level mismatch at d={d}: {total_hodge_level} vs spread {observed_spread} vs {exp_lvl}",
        )

    return len(results)


def main() -> int:
    verify_frontier_checksums_subset(
        ("frontier_qp_doubly_infinite_scan.json", "frontier_4prime_crt_qr_family.json")
    )
    print("[SHA-256 OK] Verified frontier_qp_doubly_infinite_scan.json & frontier_4prime_crt_qr_family.json")

    n_qp, n_gens = verify_qp_doubly_infinite_family()
    print(
        f"[EXACT INTEGER CHECK PASSED] Doubly-infinite (q, p) family: {n_qp}/33 pairs verified "
        f"(Hodge condition, multiset orbit 8, ordered orbit phi(qp), w_2=1, {n_gens} G_std generators = 0, "
        f"independent h(-qp) ≡ 4 mod 8, odd Delta_q = h(-qp)/4)."
    )

    n_4p = verify_4prime_crt_qr_family()
    print(
        f"[EXACT INTEGER CHECK PASSED] Quadruple-infinite 4-prime CRT-QR family: {n_4p}/2 tuples "
        f"((5,11,59,71) & (5,31,59,71)) verified across all 32 cosets "
        f"(w_4=1, 32 | h(-d), 4-valued biquadratic descent, total_hodge_level = 5 and 49)."
    )

    print("FINAL VERDICT: ALL QP & 4-PRIME FAMILY CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
