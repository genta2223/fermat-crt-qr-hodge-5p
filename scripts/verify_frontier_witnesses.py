#!/usr/bin/env python3
"""Independent exact-integer verification suite for k=2 and k=4 frontier Hodge witnesses.

Scope of Verification:
  Zero external dependencies (Python 3 standard library only). Uses explicit
  `require(condition, message)` and `exact_div(num, den, context)` guards raising
  `VerificationError` (zero `assert` statements), ensuring identical behavior under
  both `python` and `python -O`.

  [EXACT INTEGER CHECK] (pure exact integer arithmetic, zero floating-point):
    1. k = 2 minimal-length survey (`experiments/frontier/frontier_pillar3_Lmin_survey_and_d420_cert.json`,
       all 13 degrees d in {12, 15, 20, 21, 28, 33, 35, 39, 44, 51, 52, 55, 65}, 26 witnesses total:
       `L_min_any` and `L_min_even` for each degree, plus the d = 420 odd witness `any_L_le_15`):
       - Factorization d = m_1 * m_2 with gcd(m_1, m_2) == 1, exponent range 1 <= a <= d - 1,
         length L, and strict multiplicity-freeness (`len(set(exponents)) == L`).
       - Exact Parry-Shioda Hodge identity across all phi(d) units u in (Z/dZ)*:
         2 * sum_{a in eta} ((u * a) mod d) == d * L.
       - Atomic parity functional w_2(eta) == 1 on the subgroup E_2(d) = {x : x ≡ ±1 (mod m_i)}
         of order 4, together with explicit verification that w_2(g) ≡ 0 (mod 2) on all
         generators of G_std(d).

    2. k = 4 canonical clean witnesses (`experiments/frontier/frontier_clean_witnesses_cert.json`,
       all 7 witnesses: `d420_odd` L=15, `d420_even` L=16, `d660_even` L=32, `d780_even` L=132,
       `d924_odd` L=17, `d924_even` L=18, `d1155_even` L=146):
       - Factorization d = m_1 * m_2 * m_3 * m_4 into pairwise coprime prime-power factors,
         exponent range 1 <= a <= d - 1, recorded length L, distinct exponent count, and
         even/odd parity of L.
       - Zero complementary pairs (`complement_pairs == 0`): no two entries (at distinct positions
         i < j in the exponent multiset) sum to d, i.e. min(v_a, v_{d-a}) == 0 for 1 <= a < d/2
         and v_{d/2} <= 1 when 2 | d.
       - Exact Parry-Shioda Hodge identity across all phi(d) units u in (Z/dZ)*:
         2 * sum_{a in eta} ((u * a) mod d) == d * L.
       - Atomic parity functional w_4(eta) == 1 on E_4(d) = {x : x ≡ ±1 (mod m_i) for i=1..4}
         of order 16, together with explicit verification that w_4 vanishes mod 2 on all
         generators of G_std(d) and all oldcharacters lifted from proper divisors of d.
"""

from __future__ import annotations

from collections import Counter
import hashlib
import json
import math
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
FRONTIER_DIR = REPO_ROOT / "experiments" / "frontier"
CHECKSUMS_PATH = FRONTIER_DIR / "CHECKSUMS.sha256"
SURVEY_JSON_PATH = FRONTIER_DIR / "frontier_pillar3_Lmin_survey_and_d420_cert.json"
CLEAN_JSON_PATH = FRONTIER_DIR / "frontier_clean_witnesses_cert.json"
LP_MODEL_PATH = FRONTIER_DIR / "d420_L_le_14_infeas.lp"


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


def distinct_prime_factors(n: int) -> list[int]:
    require(n >= 2, f"Expected n >= 2, got {n}")
    factors: list[int] = []
    x = n
    f = 2
    while f * f <= x:
        if x % f == 0:
            factors.append(f)
            while x % f == 0:
                x //= f
        f += 1
    if x > 1:
        factors.append(x)
    return factors


def verify_pairwise_coprime_moduli(d: int, mods: list[int]) -> None:
    prod_m = 1
    for m in mods:
        require(m >= 3, f"Expected modulus factor >= 3 in {mods} for d={d}")
        prod_m *= m
    require(prod_m == d, f"Product of mods {mods} != d={d}")
    for i in range(len(mods)):
        for j in range(i + 1, len(mods)):
            require(math.gcd(mods[i], mods[j]) == 1, f"Non-coprime factors in {mods} for d={d}")


def compute_wk_support(d: int, mods: list[int]) -> set[int]:
    """Return E_k(d) = {1 <= x < d : x ≡ ±1 (mod m) for every m in mods}."""
    verify_pairwise_coprime_moduli(d, mods)
    k = len(mods)
    support = {
        x
        for x in range(1, d)
        if all((x % m) in (1, m - 1) for m in mods)
    }
    require(len(support) == (1 << k), f"Expected |E_{k}({d})| == {1 << k}, got {len(support)}")
    require(all(math.gcd(x, d) == 1 for x in support), f"Non-unit found in E_{k}({d})")
    return support


def verify_wk_vanishes_on_g_std(d: int, w_support: set[int]) -> int:
    """Verify w_k(g) ≡ 0 (mod 2) on all generators of G_std(d) = <D_d, U_{p | d} S_p>_Z."""
    checked = 0

    # 1. Complementary pair generators D_d: e_a + e_{d - a} (including 2*e_{d/2} at a = d/2 when 2 | d)
    for a in range(1, d // 2 + 1):
        b = d - a
        tup = (a, b)
        w_val = sum(1 for t in tup if t in w_support) % 2
        require(w_val == 0, f"D_d generator {tup} failed w_k vanishing at d={d}")
        checked += 1

    # 2. Separate half-period singleton check (when 2 | d) for the even-length adjustment lemma:
    #    w_k(e_{d/2}) == 0 because d/2 is not a unit in (Z/dZ)* while E_k(d) subset (Z/dZ)*.
    if d % 2 == 0:
        half_elem = exact_div(d, 2, f"d/2 for even d={d}")
        w_half = 1 if half_elem in w_support else 0
        require(w_half == 0, f"Half-period singleton e_{{d/2}} ({half_elem}) failed w_k(e_{{d/2}}) == 0 at d={d}")

    # 3. Prime distribution relations S_p for every prime p | d:
    #    g_{p, x} = sum_{j=0}^{p-1} [x + j*(d/p) mod d] + [(-p*x) mod d] whenever p*x != 0 (mod d).
    for p in distinct_prime_factors(d):
        step = exact_div(d, p, f"d/p for d={d}, p={p}")
        for x in range(1, d):
            if (p * x) % d == 0:
                continue
            terms = [((x + j * step) % d) for j in range(p)] + [(-p * x) % d]
            require(all(t != 0 for t in terms), f"Zero residue in S_{p} generator at d={d}, x={x}")
            w_val = sum(1 for t in terms if t in w_support) % 2
            require(w_val == 0, f"S_{p} generator at x={x} failed w_k vanishing at d={d}")
            checked += 1

    # 4. Proper-divisor lift check (confirming w_k vanishes on all oldcharacters lifted from d' | d, d' < d):
    #    Every element supported on multiples of g > 1 (g | d) has zero intersection with E_k(d) subset (Z/dZ)*.
    for x in w_support:
        require(math.gcd(x, d) == 1, f"Non-unit {x} in w_k support at d={d}")

    return checked


def count_complement_pairs(d: int, exponents: list[int]) -> int:
    """Count disjoint complementary pairs {a, d - a} extractable from the multiset `exponents`."""
    counts = Counter(exponents)
    pairs = 0
    for a in range(1, (d + 1) // 2):
        pairs += min(counts[a], counts[d - a])
    if d % 2 == 0:
        pairs += counts[d // 2] // 2
    return pairs


def verify_single_witness(
    label: str,
    d: int,
    mods: list[int],
    exponents: list[int],
    expected_L: int,
    expected_distinct: int,
    expected_mult_free: bool,
    expected_units: int,
    require_even_flag: bool | None,
    require_zero_complements: bool,
    units_cache: dict[int, list[int]],
    wk_cache: dict[tuple[int, tuple[int, ...]], set[int]],
) -> None:
    require(len(exponents) == expected_L, f"{label}: len(exponents)={len(exponents)} != L={expected_L}")
    require(
        all(isinstance(a, int) and 1 <= a <= d - 1 for a in exponents),
        f"{label}: exponent out of range 1..{d - 1}",
    )
    require(exponents == sorted(exponents), f"{label}: exponents are not in nondecreasing sorted order")

    distinct_cnt = len(set(exponents))
    is_mult_free = distinct_cnt == expected_L
    require(distinct_cnt == expected_distinct, f"{label}: distinct_count={distinct_cnt} != {expected_distinct}")
    require(is_mult_free == expected_mult_free, f"{label}: multiplicity_free={is_mult_free} != {expected_mult_free}")

    if require_even_flag is True:
        require(expected_L % 2 == 0, f"{label}: expected even L, got {expected_L}")
    elif require_even_flag is False:
        require(expected_L % 2 == 1, f"{label}: expected odd L, got {expected_L}")

    if require_zero_complements:
        comp_pairs = count_complement_pairs(d, exponents)
        require(comp_pairs == 0, f"{label}: expected 0 complement pairs, found {comp_pairs}")
        # Double-check pairwise sum != d across all index pairs i < j
        for i in range(len(exponents)):
            for j in range(i + 1, len(exponents)):
                require(
                    exponents[i] + exponents[j] != d,
                    f"{label}: complementary pair ({exponents[i]}, {exponents[j]}) sums to d={d}",
                )

    if d not in units_cache:
        units_cache[d] = [u for u in range(1, d) if math.gcd(u, d) == 1]
    units = units_cache[d]
    require(len(units) == expected_units, f"{label}: phi({d})={len(units)} != {expected_units}")

    # Exact integer Parry-Shioda Hodge identity: 2 * sum_{a in eta} ((u * a) mod d) == d * L
    target_twice_sum = d * expected_L
    for u in units:
        twice_sum = 2 * sum((u * a) % d for a in exponents)
        require(
            twice_sum == target_twice_sum,
            f"{label}: Hodge condition failed at u={u}: 2*sum={twice_sum} != d*L={target_twice_sum}",
        )

    cache_key = (d, tuple(mods))
    if cache_key not in wk_cache:
        w_supp = compute_wk_support(d, mods)
        verify_wk_vanishes_on_g_std(d, w_supp)
        wk_cache[cache_key] = w_supp
    w_support = wk_cache[cache_key]

    w_val = sum(1 for a in exponents if a in w_support) % 2
    require(w_val == 1, f"{label}: expected w_{len(mods)}(eta) == 1, got {w_val}")


def verify_k2_survey(
    units_cache: dict[int, list[int]],
    wk_cache: dict[tuple[int, tuple[int, ...]], set[int]],
) -> int:
    data = json.loads(SURVEY_JSON_PATH.read_text(encoding="utf-8"))
    survey = data["k2_Lmin_survey"]
    expected_degrees = [12, 15, 20, 21, 28, 33, 35, 39, 44, 51, 52, 55, 65]
    actual_degrees = [int(entry["d"]) for entry in survey]
    require(
        actual_degrees == expected_degrees,
        f"k=2 survey degrees {actual_degrees} != {expected_degrees}",
    )

    verified_count = 0
    for entry in survey:
        d = int(entry["d"])
        mods = [int(m) for m in entry["mods"]]
        require(len(mods) == 2, f"Expected k=2 mods for d={d}, got {mods}")
        mmrv_ub = int(entry["mmrv_table1_ell_2d_ub"])

        rec_any = entry["L_min_any"]
        rec_even = entry["L_min_even"]
        require(int(rec_any["L_min"]) == mmrv_ub, f"d={d}: L_min_any != MMRV Table 1 bound {mmrv_ub}")
        require(int(rec_even["L_min"]) >= int(rec_any["L_min"]), f"d={d}: L_min_even < L_min_any")

        for tag, rec, even_req in (("L_min_any", rec_any, None), ("L_min_even", rec_even, True)):
            require(bool(rec["multiplicity_free"]) is True, f"d={d} {tag}: expected multiplicity-free")
            require(int(rec["w_k"]) == 1, f"d={d} {tag}: recorded w_k != 1")
            verify_single_witness(
                label=f"k2_d{d}_{tag}",
                d=d,
                mods=mods,
                exponents=[int(x) for x in rec["exponents"]],
                expected_L=int(rec["L_min"]),
                expected_distinct=int(rec["distinct_count"]),
                expected_mult_free=True,
                expected_units=int(rec["all_units_verified"]),
                require_even_flag=even_req,
                require_zero_complements=False,
                units_cache=units_cache,
                wk_cache=wk_cache,
            )
            verified_count += 1

    # Also check the d=420 odd length-15 witness archived in the same JSON
    d420_rec = data["d420_infeasibility_audit"]["any_L_le_15"]
    verify_single_witness(
        label="d420_audit_any_L_le_15",
        d=420,
        mods=[4, 3, 5, 7],
        exponents=[int(x) for x in d420_rec["exponents"]],
        expected_L=15,
        expected_distinct=15,
        expected_mult_free=True,
        expected_units=96,
        require_even_flag=False,
        require_zero_complements=True,
        units_cache=units_cache,
        wk_cache=wk_cache,
    )

    return verified_count


def verify_k4_clean_witnesses(
    units_cache: dict[int, list[int]],
    wk_cache: dict[tuple[int, tuple[int, ...]], set[int]],
) -> int:
    data = json.loads(CLEAN_JSON_PATH.read_text(encoding="utf-8"))
    witnesses = data["clean_k4_witnesses"]

    expected_specs: list[tuple[str, int, int, bool]] = [
        ("d420_odd", 420, 15, False),
        ("d420_even", 420, 16, True),
        ("d660_even", 660, 32, True),
        ("d780_even", 780, 132, True),
        ("d924_odd", 924, 17, False),
        ("d924_even", 924, 18, True),
        ("d1155_even", 1155, 146, True),
    ]
    require(
        list(witnesses.keys()) == [k for k, _, _, _ in expected_specs],
        f"Unexpected clean_k4_witnesses keys: {list(witnesses.keys())}",
    )

    verified_count = 0
    for key, exp_d, exp_L, exp_even in expected_specs:
        rec = witnesses[key]
        d = int(rec["d"])
        L = int(rec["L"])
        mods = [int(m) for m in rec["mods"]]
        require(d == exp_d and L == exp_L, f"{key}: (d, L)=({d}, {L}) != ({exp_d}, {exp_L})")
        require(len(mods) == 4, f"{key}: expected k=4 mods, got {mods}")
        require(int(rec["complement_pairs"]) == 0, f"{key}: recorded complement_pairs != 0")
        require(int(rec["w_k"]) == 1, f"{key}: recorded w_k != 1")

        verify_single_witness(
            label=f"clean_k4_{key}",
            d=d,
            mods=mods,
            exponents=[int(x) for x in rec["exponents"]],
            expected_L=L,
            expected_distinct=int(rec["distinct_count"]),
            expected_mult_free=bool(rec["multiplicity_free"]),
            expected_units=int(rec["all_units_verified"]),
            require_even_flag=exp_even,
            require_zero_complements=True,
            units_cache=units_cache,
            wk_cache=wk_cache,
        )
        verified_count += 1

    require(
        data.get("d420_lp_model_file") == LP_MODEL_PATH.name and LP_MODEL_PATH.is_file(),
        f"Missing referenced LP model file: {LP_MODEL_PATH}",
    )
    return verified_count


def main() -> int:
    verify_frontier_checksums_subset(
        (
            "frontier_pillar3_Lmin_survey_and_d420_cert.json",
            "frontier_clean_witnesses_cert.json",
            "d420_L_le_14_infeas.lp",
        )
    )
    print(
        "[SHA-256 OK] Verified frontier_pillar3_Lmin_survey_and_d420_cert.json, "
        "frontier_clean_witnesses_cert.json, & d420_L_le_14_infeas.lp"
    )

    units_cache: dict[int, list[int]] = {}
    wk_cache: dict[tuple[int, tuple[int, ...]], set[int]] = {}

    n_k2 = verify_k2_survey(units_cache, wk_cache)
    print(
        f"[EXACT INTEGER CHECK PASSED] k = 2 minimal-length survey: {n_k2}/26 witnesses across all 13 degrees "
        f"verified (range, multiplicity-free, exact Hodge identity 2*sum <ua>_d == d*L on all units, "
        f"w_2(eta) = 1, w_2(G_std) = 0; plus d=420 L=15 odd witness)."
    )

    n_k4 = verify_k4_clean_witnesses(units_cache, wk_cache)
    print(
        f"[EXACT INTEGER CHECK PASSED] k = 4 canonical clean witnesses: {n_k4}/7 witnesses verified "
        f"(d420_odd L=15, d420_even L=16, d660_even L=32, d780_even L=132, d924_odd L=17, d924_even L=18, "
        f"d1155_even L=146; exact Hodge identity on all units, 0 complement pairs, w_4(eta) = 1, w_4(G_std) = 0)."
    )

    print("FINAL VERDICT: ALL FRONTIER WITNESS CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
