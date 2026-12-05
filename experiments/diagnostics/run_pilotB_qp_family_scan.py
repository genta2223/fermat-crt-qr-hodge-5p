#!/usr/bin/env python3
"""Standalone exploratory scan (Pilot B): general odd semiprime d = q*p CRT-QR Hodge families.

Scope Note:
  This exploratory diagnostic script is separate from the audited verification suite
  (`scripts/verify_5p_theorem.py`). For odd primes q in {3, 5, 7, 11, 13} and primes
  p < 220 with p ≡ 3 (mod 4), it scans balanced half-subsets A of (Z/qZ)* (|A| = (q-1)/2,
  A ∩ (-A) = empty, 1 in A) to test when the rank-1 CRT-QR indicator
      eta_{qp} = 1_A (x) 1_{QR_p}
  satisfies the Parry-Shioda Hodge condition across all units u in (Z/qpZ)*, recording
  multiset Galois orbit sizes and CRT parity values w_{qp,1}(eta_{qp}).
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path


OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "pilotB_qp_family_scan.json"


class DiagnosticVerificationError(RuntimeError):
    """Raised when an internal consistency condition fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise DiagnosticVerificationError(message)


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


def scan_q_family(q: int, p_limit: int = 220) -> list[dict]:
    """Scan all balanced half-subsets A of (Z/qZ)* with 1 in A across primes p ≡ 3 (mod 4)."""
    require(q >= 3 and q % 2 == 1, f"Expected odd prime q >= 3, got {q}")
    half_q = (q - 1) // 2
    pairs = [(x, q - x) for x in range(2, half_q + 1)]
    candidate_subsets = [
        frozenset([1] + [pairs[i][choices[i]] for i in range(len(pairs))])
        for choices in itertools.product((0, 1), repeat=len(pairs))
    ]

    test_primes = [p for p in range(7, p_limit) if is_prime(p) and p != q and p % 4 == 3]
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
            target = (d * L) // 2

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
                q_vals = sorted({sum((u * x) % d for x in alpha1) // d for u in units})
                dq = max(q_vals) - min(q_vals)
                disc_qp = -q * p if ((-q * p) % 4 == 1) else -4 * q * p
                h_qp = class_number_neg_disc(disc_qp)
                sample_records.append({
                    "p": p,
                    "d": d,
                    "L": L,
                    "mset_orb": mset_orb,
                    "w_parity": w_val,
                    "q_vals_count": len(q_vals),
                    "dq": dq,
                    "D_qp": disc_qp,
                    "h_qp": h_qp,
                    "ratio_h_over_dq": (h_qp / dq) if dq > 0 else None,
                })

        if len(valid_primes) >= 3:
            hits.append({
                "q": q,
                "A": sorted(subset_a),
                "num_valid_primes": len(valid_primes),
                "valid_p_mod_4q": sorted(valid_mods),
                "first_primes": valid_primes[:6],
                "samples": sample_records,
            })
    return hits


def main() -> int:
    t0 = time.time()
    print("=" * 80)
    print("EXPLORATORY DIAGNOSTIC (PILOT B): GENERAL d = q*p CRT-QR FAMILY SCAN")
    print("=" * 80)

    all_results: list[dict] = []
    for q in (3, 5, 7, 11, 13):
        t_q = time.time()
        hits = scan_q_family(q, p_limit=220)
        all_results.extend(hits)
        print(f"[q = {q:2d} (q mod 4 = {q % 4})] Found {len(hits)} Hodge-valid balanced subset(s) A in {time.time() - t_q:.2f}s")
        for rec in hits[:6]:
            s0 = rec["samples"][0]
            print(
                f"  A={str(rec['A']):22s} | p mod {4 * q:2d} in {str(rec['valid_p_mod_4q']):14s} | "
                f"mset_orb={s0['mset_orb']:2d} | w={s0['w_parity']} | dq={s0['dq']}, h={s0['h_qp']}"
            )

    payload = {"pilot": "B_qp_general_scan", "results": all_results}
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"[Saved] {OUT_JSON} ({time.time() - t0:.2f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
