#!/usr/bin/env python3
"""Standalone exploratory scan (Pilot B): finite odd semiprime d = q*p CRT-QR candidate scan.

Scope Note:
  This exploratory diagnostic script is separate from the audited verification suite
  (`scripts/verify_5p_theorem.py`). Over the finite scan window q in {3, 5, 7, 11, 13}
  and primes 7 <= p < 220 with p ≡ 3 (mod 4) (p != q), it tests balanced half-subsets
  A subset (Z/qZ)* (|A| = (q-1)/2, A ∩ (-A) = empty, 1 in A) for which the rank-1
  CRT-QR indicator eta_{qp} = 1_A (x) 1_{QR_p} satisfies the Parry-Shioda condition
  on at least 3 primes p in the window. It also verifies exact divisibility `% d == 0`
  prior to dividing slice sums of alpha_1 by d, and records multiplicative orbit
  equivalences among the detected subsets A mod q (e.g., A_2 ≡ 7*A_1 mod 13 at q = 13).
  These finite-window observations do NOT establish a general theorem for all q ≡ 1 (mod 4).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path


OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "pilotB_qp_family_scan.json"
Q_SCAN_LIST = (3, 5, 7, 11, 13)
P_SCAN_MIN = 7
P_SCAN_LIMIT = 220
MIN_VALID_PRIMES = 3


class DiagnosticVerificationError(RuntimeError):
    """Raised when an internal arithmetic consistency condition fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise DiagnosticVerificationError(message)


def exact_div(numerator: int, denominator: int, context: str) -> int:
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
    for i in range(3, math.isqrt(n) + 1, 2):
        if n % i == 0:
            return False
    return True


def class_number_neg_disc(D: int) -> int:
    """Exact h(D) for negative fundamental discriminant D < 0 (D != -3, -4)."""
    require(D < -4 and (D % 4) in (0, 1), f"Unexpected discriminant D={D}")
    abs_d = -D
    a_max = int(math.sqrt(abs_d / 3.0))
    h = 0
    for a in range(1, a_max + 1):
        for b in range(-a + 1, a + 1):
            num = b * b + abs_d
            if num % (4 * a) == 0:
                c = num // (4 * a)
                if c >= a and math.gcd(a, math.gcd(abs(b), c)) == 1:
                    if a == c and b < 0:
                        continue
                    h += 1
    return h


def find_unit_multiplier_mod_q(q: int, a_base: list[int], a_target: list[int]) -> int | None:
    """Return u in (Z/qZ)* such that u * a_base ≡ a_target (mod q) as sets, if any."""
    target_set = set(a_target)
    for u in range(1, q):
        if math.gcd(u, q) == 1:
            if {(u * x) % q for x in a_base} == target_set:
                return u
    return None


def scan_q_family(q: int, p_limit: int = P_SCAN_LIMIT) -> list[dict]:
    """Scan all balanced half-subsets A of (Z/qZ)* with 1 in A across primes 7 <= p < p_limit, p ≡ 3 (mod 4)."""
    require(q >= 3 and q % 2 == 1, f"Expected odd prime q >= 3, got {q}")
    half_q = exact_div(q - 1, 2, f"(q-1)/2 for q={q}")
    pairs = [(x, q - x) for x in range(2, half_q + 1)]
    candidate_subsets = [
        frozenset([1] + [pairs[i][choices[i]] for i in range(len(pairs))])
        for choices in itertools.product((0, 1), repeat=len(pairs))
    ]

    test_primes = [p for p in range(P_SCAN_MIN, p_limit) if is_prime(p) and p != q and p % 4 == 3]
    hits: list[dict] = []

    for subset_a in candidate_subsets:
        valid_primes: list[int] = []
        valid_mods: set[int] = set()
        sample_records: list[dict] = []

        for p in test_primes:
            d = q * p
            qr_p = {pow(x, 2, p) for x in range(1, p)}
            eta = [x for x in range(1, d) if (x % q) in subset_a and (x % p) in qr_p]
            L = len(eta)
            if L == 0 or (d * L) % 2 != 0:
                continue
            target = exact_div(d * L, 2, f"d*L/2 at q={q}, p={p}")

            units = [u for u in range(1, d) if math.gcd(u, d) == 1]
            if not all(sum((u * x) % d for x in eta) == target for u in units):
                continue

            valid_primes.append(p)
            valid_mods.add(p % (4 * q))

            if len(sample_records) < 4:
                mset_orb = len({tuple(sorted((u * x) % d for x in eta)) for u in units})
                w_val = sum(
                    1 for x in eta if (x % q) in (1, q - 1) and (x % p) in (1, p - 1)
                ) % 2
                alpha1 = [x for x in range(1, d) if (x % q) == 1 and (x % p) in qr_p]
                slice_sums = [sum((u * x) % d for x in alpha1) for u in units]
                alpha1_divisible = all(s_val % d == 0 for s_val in slice_sums)
                disc_qp = -q * p if ((-q * p) % 4 == 1) else -4 * q * p
                h_qp = class_number_neg_disc(disc_qp)
                if alpha1_divisible:
                    q_vals = sorted(
                        {
                            exact_div(s_val, d, f"alpha_1 slice sum at q={q}, p={p}")
                            for s_val in slice_sums
                        }
                    )
                    dq = max(q_vals) - min(q_vals)
                    q_vals_count: int | None = len(q_vals)
                    ratio_h_dq: float | None = (h_qp / dq) if dq > 0 else None
                else:
                    q_vals_count = None
                    dq = None
                    ratio_h_dq = None
                sample_records.append({
                    "p": p,
                    "d": d,
                    "L": L,
                    "mset_orb": mset_orb,
                    "w_parity": w_val,
                    "alpha1_divisible_by_d": alpha1_divisible,
                    "q_vals_count": q_vals_count,
                    "dq": dq,
                    "D_qp": disc_qp,
                    "h_qp": h_qp,
                    "ratio_h_over_dq": ratio_h_dq,
                })

        if len(valid_primes) >= MIN_VALID_PRIMES:
            a_sorted = sorted(subset_a)
            mult_from_first = (
                find_unit_multiplier_mod_q(q, hits[0]["A"], a_sorted) if hits else 1
            )
            hits.append({
                "q": q,
                "A": a_sorted,
                "multiplier_from_first_candidate_mod_q": mult_from_first,
                "num_valid_primes": len(valid_primes),
                "valid_p_mod_4q": sorted(valid_mods),
                "first_primes": valid_primes[:6],
                "samples": sample_records,
            })
    return hits


def main() -> int:
    t0 = time.time()
    print("=" * 84)
    print("EXPLORATORY DIAGNOSTIC (PILOT B): FINITE d = q*p CRT-QR CANDIDATE SCAN")
    print("=" * 84)

    all_results: list[dict] = []
    for q in Q_SCAN_LIST:
        t_q = time.time()
        hits = scan_q_family(q, p_limit=P_SCAN_LIMIT)
        all_results.extend(hits)
        print(
            f"[q = {q:2d} (q mod 4 = {q % 4})] Found {len(hits)} candidate subset(s) A "
            f"(>= {MIN_VALID_PRIMES} valid primes in [{P_SCAN_MIN}, {P_SCAN_LIMIT})) in {time.time() - t_q:.2f}s"
        )
        for rec in hits[:6]:
            s0 = rec["samples"][0]
            mult_u = rec["multiplier_from_first_candidate_mod_q"]
            print(
                f"  A={str(rec['A']):22s} (u_mult={mult_u}) | p mod {4 * q:2d} in {str(rec['valid_p_mod_4q']):14s} | "
                f"mset_orb={s0['mset_orb']:2d} | w={s0['w_parity']} | dq={s0['dq']}, h={s0['h_qp']}"
            )

    payload = {
        "pilot": "B_qp_general_scan",
        "scan_parameters": {
            "q_values": list(Q_SCAN_LIST),
            "p_range": [P_SCAN_MIN, P_SCAN_LIMIT],
            "p_congruence_filter": "p ≡ 3 (mod 4), p != q",
            "min_valid_primes_threshold": MIN_VALID_PRIMES,
        },
        "results": all_results,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"[Saved] {OUT_JSON} ({time.time() - t0:.2f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
