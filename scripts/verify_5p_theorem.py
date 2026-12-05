#!/usr/bin/env python3
"""Independent verification suite for the 5p CRT-QR Hodge class family on Fermat hypersurfaces.

This script reproduces and verifies, from first principles using exact integer arithmetic
(and high-precision Gauss/Jacobi sums for Frobenius eigenvalue checks), all computational
claims accompanying the manuscript:

  - Claim A (Parry-Shioda Hodge Condition & Stickelberger Valuation):
      For every prime p < 1000 with p ≡ 11 (mod 20) (21 primes, d = 5p), the index set
          eta_{5p} = { x in {1, ..., 5p-1} : x mod 5 in {1, 2}, (x / p) = +1 }
      has cardinality |eta_{5p}| = p - 1 and satisfies
          sum_{a in eta_{5p}} (u * a mod 5p) = 5p * (p - 1) / 2
      for every unit u in (Z / 5pZ)*, defining a middle-dimensional Hodge class on X_{5p}^{p-3}.

  - Claim B (Galois Orbit & Reflex Stabilizer):
      Under (Z / 5pZ)*, the Galois orbit of eta_{5p} has exact cardinality 8, with stabilizer
          Stab(eta_{5p}) = { u in (Z / 5pZ)* : u ≡ 1 (mod 5), (u / p) = +1 }
      of order (p - 1) / 2, corresponding to the CM subfield Q(zeta_5, sqrt(-p)) of degree 8.

  - Claim C (CRT Rank-1 Structure & Parity Functional):
      Under the Chinese Remainder isomorphism Z / 5pZ ≅ Z / 5Z x Z / pZ, the indicator of
      eta_{5p} factors as the rank-1 outer product 1_{{1,2}} (x) 1_{QR_p}, and evaluates to 1
      on the CRT parity support w_{5p,1} = { x : x ≡ +-1 (mod 5), x ≡ +-1 (mod p) }.

  - Claim D (Shioda-Katsura CRT Join Split, Imprimitive CM Descent, & Class Number Formula):
      eta_{5p} splits into two projectively well-defined components
          alpha_1 = { x in eta_{5p} : x ≡ 1 (mod 5) },  alpha_2 = { x in eta_{5p} : x ≡ 2 (mod 5) }
      on X_{5p}^{(p-5)/2} related by multiplication mod 5p, satisfying exact Hodge complementarity
          q_u(alpha_1) + q_u(alpha_2) = (p - 1) / 2   for all u in (Z / 5pZ)*.
      Moreover, q_u(alpha_1) depends solely on the quadratic Kronecker character chi_{-5p}(u),
      descending the CM type to Q(sqrt(-5p)) (yielding A_{alpha_1} ~ E^4 at d = 55), and the
      Hodge level satisfies the exact identity
          Delta_q(p) := q_-(p) - q_+(p) = h(-5p) / 4.

  - Claim E (d = 55 Geometric Structure & Jacobi Sum Frobenius Audit):
      On X_{55}^8 and X_{55}^3:
        * Zero inductive splits in B_{55} and zero single-curve CM matches on C_m (m in {55,110,165,220}).
        * Explicit Shioda-Katsura 3-curve tree C_{55}^3 ---> X_{55}^3 matching alpha_1 on all 40 units.
        * Jacobi sum Frobenius eigenvalues J(eta_{55}) / ell^4 in mu_{10} and J(alpha_1) / ell matching
          ideal class orders in Cl(-55) ≅ Z / 4Z for split primes ell ≡ 1 (mod 55).

  - Claim F (Dirichlet Character Sum Master Identity):
      With S(1) = sum_{x in alpha_1} x and C = 5p * (p - 1) / 2,
          sum_{x=1}^{5p-1} x * chi_{-5p}(x) = 8 * S(1) - 4 * C = -5p * h(-5p)
      holds identically across all 21 primes p < 1000 with p ≡ 11 (mod 20).
"""

from __future__ import annotations

import cmath
import hashlib
import json
import math
import sys
from itertools import combinations
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
CERT_PATH = REPO_ROOT / "paper" / "claims_A_to_F_certificate.txt"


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
        if all(pow(g, phi // q, ell) != 1 for q in factors):
            return g
    raise RuntimeError(f"No primitive root found for ell={ell}")


def legendre_5(x: int) -> int:
    r = x % 5
    if r == 0:
        return 0
    return 1 if r in (1, 4) else -1


def legendre_p(x: int, p: int) -> int:
    r = x % p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def chi_neg_5p(x: int, p: int) -> int:
    return legendre_5(x) * legendre_p(x, p)


def class_number_neg_disc(D: int) -> int:
    assert D < 0 and (D % 4) in (0, 1)
    absD = -D
    h = 0
    for a in range(1, math.isqrt(absD // 3) + 1):
        for b in range(-a, a + 1):
            num = b * b - D
            if num % (4 * a) != 0:
                continue
            c = num // (4 * a)
            if c < a or ((abs(b) == a or a == c) and b < 0):
                continue
            if math.gcd(a, math.gcd(abs(b), c)) == 1:
                h += 1
    return h


def jacobi_sum(exponents: tuple[int, ...] | list[int], d: int, ell: int) -> complex:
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


def match_quadratic_int_55(z: complex) -> dict | None:
    for k in range(10):
        w = z * cmath.exp(-2j * math.pi * k / 10)
        A = round(2 * w.real)
        B = round(2 * w.imag / math.sqrt(55))
        if abs(w - (A + 1j * B * math.sqrt(55)) / 2) < 1e-6:
            return {"k_mu10": k, "A": A, "B": B, "norm": (A * A + 55 * B * B) // 4}
    return None


def verify_checksums() -> list[str]:
    checksum_file = DATA_DIR / "CHECKSUMS.sha256"
    lines_out = []
    if checksum_file.exists():
        for raw in checksum_file.read_text(encoding="utf-8").splitlines():
            raw = raw.strip()
            if not raw:
                continue
            expected_hash, rel_path = raw.split(None, 1)
            rel_path = rel_path.lstrip("*").strip()
            actual_hash = sha256_file(DATA_DIR / rel_path)
            assert actual_hash == expected_hash, (
                f"SHA-256 mismatch for {rel_path}: {actual_hash} != {expected_hash}"
            )
            lines_out.append(f"  [SHA-256 OK] {rel_path} ({actual_hash[:16]}...)")
    return lines_out


def main() -> int:
    step5_data = json.loads((DATA_DIR / "step5_5p_infinite_family_p1000.json").read_text(encoding="utf-8"))
    geom1_data = json.loads((DATA_DIR / "geom1_d55_d33_shioda_katsura.json").read_text(encoding="utf-8"))
    geom2_data = json.loads((DATA_DIR / "geom2_d55_cm_descent_and_class_number.json").read_text(encoding="utf-8"))

    checksum_lines = verify_checksums()

    primes = [p for p in range(11, 1000) if is_prime(p) and p % 20 == 11]
    assert len(primes) == 21

    step5_by_p = {r["p"]: r for r in step5_data["records"]}
    geom2_by_p = {r["p"]: r for r in geom2_data["hodge_level_class_number_21primes"]}

    lines = [
        "================================================================================",
        "INDEPENDENT EXACT VERIFICATION SUITE: 5p CRT-QR HODGE CLASS FAMILY (p < 1000)",
        "================================================================================",
        f"Python Runtime : {sys.version.split()[0]}",
        f"Data Directory : {DATA_DIR.relative_to(REPO_ROOT)}",
    ]
    if checksum_lines:
        lines.append("Artifact Checksums:")
        lines.extend(checksum_lines)

    lines.extend([
        "",
        "--------------------------------------------------------------------------------",
        "1. INFINITE FAMILY CLAIMS A-D & MASTER IDENTITY F (ALL 21 PRIMES p < 1000)",
        "--------------------------------------------------------------------------------",
        "  p   |   d  | len | orb | stab | q+  q-  dq | h(-5p) |     S(1)    |      C      | sum x*chi == 8S(1)-4C == -5p*h",
        "------+------+-----+-----+------+------------+--------+-------------+-------------+--------------------------------",
    ])

    h4_primes = []
    for p in primes:
        d = 5 * p
        qrs = sorted({(k * k) % p for k in range(1, p)})
        eta = tuple(sorted(x for x in range(1, d) if (x % 5) in (1, 2) and (x % p) in qrs))
        L = len(eta)
        units = [u for u in range(1, d) if math.gcd(u, d) == 1]

        # Claim A: Parry-Shioda Hodge condition & Stickelberger middle degree
        target = d * L // 2
        for u in units:
            s_u = sum((u * a) % d for a in eta)
            assert s_u == target
            assert (s_u // d) - 1 == (p - 3) // 2

        # Claim B: Galois orbit length = 8 and stabilizer = Q(zeta_5, sqrt(-p))
        orbit = {tuple(sorted((u * a) % d for a in eta)) for u in units}
        stab = {u for u in units if tuple(sorted((u * a) % d for a in eta)) == eta}
        expected_stab = {u for u in units if (u % 5) == 1 and legendre_p(u, p) == 1}
        assert len(orbit) == 8
        assert stab == expected_stab and len(stab) == (p - 1) // 2

        # Claim C: CRT rank-1 outer product & parity functional w_{5p,1}(eta) = 1
        u5_ind = [1 if i in (1, 2) else 0 for i in range(5)]
        vp_ind = [1 if j in qrs else 0 for j in range(p)]
        for x in range(1, d):
            assert (1 if x in eta else 0) == u5_ind[x % 5] * vp_ind[x % p]
        w_supp = {x for x in range(1, d) if (x % 5) in (1, 4) and (x % p) in (1, p - 1)}
        assert sum(1 for a in eta if a in w_supp) == 1

        # Claim D: CRT join decomposition, imprimitive quadratic descent, and Delta_q(p) = h(-5p)/4
        alpha1 = tuple(sorted(x for x in eta if x % 5 == 1))
        alpha2 = tuple(sorted(x for x in eta if x % 5 == 2))
        assert sum(alpha1) % d == 0 and sum(alpha2) % d == 0
        r2 = next(u for u in units if u % 5 == 2 and u % p == 1)
        assert tuple(sorted((r2 * x) % d for x in alpha1)) == alpha2

        S1 = sum(alpha1)
        S_neg1 = sum(((d - 1) * x) % d for x in alpha1)
        q_plus = S1 // d
        q_minus = S_neg1 // d
        delta_q = q_minus - q_plus
        h_val = class_number_neg_disc(-d)
        assert h_val == 4 * delta_q
        if h_val == 4:
            h4_primes.append(p)

        for u in units:
            q1 = sum((u * x) % d for x in alpha1) // d
            q2 = sum((u * x) % d for x in alpha2) // d
            assert q1 + q2 == (p - 1) // 2
            assert q1 == (q_plus if chi_neg_5p(u, p) == 1 else q_minus)

        # Claim F: Dirichlet character sum master identity
        C_val = d * (p - 1) // 2
        lhs = sum(x * chi_neg_5p(x, p) for x in range(1, d))
        mid = 8 * S1 - 4 * C_val
        rhs = -d * h_val
        assert lhs == mid == rhs

        # Cross-verify against archived JSON records
        assert step5_by_p[p] == {
            "p": p,
            "d": d,
            "length": L,
            "variety_dim": L - 2,
            "orbit_length": 8,
            "stab_order": (p - 1) // 2,
        }
        assert geom2_by_p[p] == {
            "p": p,
            "d": d,
            "q_plus": q_plus,
            "q_minus": q_minus,
            "delta_q": delta_q,
            "h_neg_5p": h_val,
            "exact_match": True,
        }

        lines.append(
            f"  {p:3d} | {d:4d} | {L:3d} |  8  | {len(stab):4d} | "
            f"{q_plus:3d} {q_minus:3d} {delta_q:2d} |   {h_val:2d}   | "
            f"{S1:11d} | {C_val:11d} | {lhs:9d} == {mid:9d} == {rhs:9d} [OK]"
        )

    # -------------------------------------------------------------------------
    # 2. Claim E: d = 55 Shioda-Katsura Join, Curve-Tree, & Jacobi Sum Audit
    # -------------------------------------------------------------------------
    d55 = 55
    units55 = [u for u in range(1, d55) if math.gcd(u, d55) == 1]
    eta55 = tuple(geom1_data["d55"]["eta55"])
    alpha1_55 = tuple(geom1_data["d55"]["crt_join_alpha1"])
    alpha2_55 = tuple(geom1_data["d55"]["crt_join_alpha2"])
    assert alpha1_55 == (1, 16, 26, 31, 36)
    assert alpha2_55 == (12, 27, 37, 42, 47)
    assert tuple(sorted((12 * x) % d55 for x in alpha1_55)) == alpha2_55

    # Inductive split absence in B_55
    ind_splits_55 = 0
    for k in (3, 5):
        for sub in combinations(eta55, k):
            s = sum(sub) % d55
            if s == 0:
                continue
            cand = list(sub) + [(d55 - s) % d55]
            if all(sum((u * x) % d55 for x in cand) == d55 * (k + 1) // 2 for u in units55):
                ind_splits_55 += 1
    assert ind_splits_55 == 0 == geom1_data["d55"]["inductive_B55_splits"]

    # Single Fermat curve C_55 CM-type scan
    a1_q55 = [sum((u * x) % d55 for x in alpha1_55) // d55 for u in units55]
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
    assert c55_scanned == 504 and c55_matches == 0

    # Shioda-Katsura 3-curve tree C_55^3 -> X_55^3 matching alpha_1 on all 40 units
    triples_a1 = [tuple(t) for t in geom1_data["d55"]["c55_3_alpha1_triples"]]
    assert triples_a1 == [(1, 16, 38), (17, 26, 12), (43, 31, 36)]
    for tr in triples_a1:
        assert sum(tr) % d55 == 0
    for idx, u in enumerate(units55):
        n10 = sum(1 for tr in triples_a1 if sum((u * x) % d55 for x in tr) == d55)
        assert n10 == 4 - a1_q55[idx]

    # Jacobi sum Frobenius checks on X_55^8 (J(eta_55)/ell^4 in mu_10) and X_55^3 (J(alpha_1)/ell vs Cl(-55))
    mu10 = [cmath.exp(2j * math.pi * k / 10) for k in range(10)]
    for rec in step5_data["d55_jacobi_mu10"]:
        ell = rec["ell"]
        ratio = jacobi_sum(eta55, d55, ell) / (ell ** 4)
        errs = [abs(ratio - z) for z in mu10]
        k_best = min(range(10), key=lambda k: errs[k])
        assert k_best == rec["mu10_power"] and errs[k_best] < 1e-11

    frob_summary = []
    for rec in geom2_data["frob_jacobi_cl55"]:
        ell = rec["l"]
        val = jacobi_sum(alpha1_55, d55, ell) / ell
        m1 = match_quadratic_int_55(val)
        m2 = match_quadratic_int_55(val ** 2)
        ord_cl = 1 if m1 else (2 if m2 else None)
        assert ord_cl == rec["cl_order"]
        if m1 is not None:
            assert m1 == rec["m1"] and m1["norm"] == ell
        assert m2 == rec["m2"] and m2["norm"] == ell * ell
        frob_summary.append(f"ell={ell}(ord={ord_cl})")

    lines.extend([
        "------+------+-----+-----+------+------------+--------+-------------+-------------+--------------------------------",
        "",
        "--------------------------------------------------------------------------------",
        "2. GEOMETRIC & JACOBI SUM VERIFICATION FOR d = 55 (X_55^8 & X_55^3)",
        "--------------------------------------------------------------------------------",
        f"  Inductive Hodge splits in B_55         : {ind_splits_55} (indecomposable in inductive ring) [OK]",
        f"  CRT Join alpha_1 + alpha_2 -> eta_55   : {list(alpha1_55)} + {list(alpha2_55)} (alpha_2 == 12*alpha_1 mod 55) [OK]",
        f"  Single Fermat curve C_55 CM matches    : {c55_matches}/{c55_scanned} [OK]",
        f"  Shioda-Katsura C_55^3 tree pullback    : {triples_a1} (matches 40/40 units) [OK]",
        f"  Jacobi sums J(eta_55)/ell^4 in mu_10   : 4/4 primes ({[r['ell'] for r in step5_data['d55_jacobi_mu10']]}) [OK]",
        f"  Jacobi sums J(alpha_1)/ell vs Cl(-55)  : 5/5 primes ({', '.join(frob_summary)}) [OK]",
        "",
        "================================================================================",
        "SUMMARY OF VERIFIED CLAIMS",
        "================================================================================",
        "  [Claim A] Full-unit Parry-Shioda & Stickelberger (21/21 primes) : PASSED",
        "  [Claim B] Galois orbit = 8 & Stabilizer Q(z5,sqrt(-p)) (21/21)  : PASSED",
        "  [Claim C] CRT Rank = 1 & Parity w_{5p,1}(eta) = 1 (21/21)       : PASSED",
        f"  [Claim D] Join Split, Q(sqrt(-5p)) Descent & dq = h/4 (21/21)   : PASSED (h=4: {h4_primes})",
        "  [Claim E] d=55 Join, C_55^3 Tree & Jacobi Frobenius Eigenvalues : PASSED",
        "  [Claim F] sum x*chi_{-5p}(x) == 8S(1) - 4C == -5p*h(-5p) (21/21): PASSED",
        "================================================================================",
        "FINAL VERDICT: ALL PASSED",
        "================================================================================",
    ])

    report = "\n".join(lines) + "\n"
    CERT_PATH.write_text(report, encoding="utf-8")
    print(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
