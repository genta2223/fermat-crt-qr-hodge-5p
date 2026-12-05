#!/usr/bin/env python3
"""Standalone empirical diagnostic script (Pilot A): 5p family asymptotics up to p < 10^6.

Scope Note:
  This exploratory diagnostic module is separate from the exact finite-range verification
  suite (`scripts/verify_5p_theorem.py`). It computes exact class numbers h(-5p) and Hodge
  levels Delta_q(p) = h(-5p)/4 across all 9,859 primes p < 10^6 with p ≡ 11 (mod 20),
  compares the empirical distribution of L(1, chi_{-5p}) against a 10^6-sample
  Granville-Soundararajan random Euler product (omitting q = 5), and checks conditional
  Littlewood-GRH extremal envelopes.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
import torch

try:
    from numba import njit, prange
except ImportError:  # Graceful fallback when numba is unavailable
    def njit(*_args, **_kwargs):
        def decorator(fn):
            return fn
        return decorator

    prange = range


OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "pilotA_5p_asymptotics_1e6.json"
OUT_PNG = OUT_DIR / "pilotA_5p_asymptotics_1e6.png"
LIMIT = 1_000_000


class DiagnosticVerificationError(RuntimeError):
    """Raised if an internal consistency check fails."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise DiagnosticVerificationError(message)


def sieve_primes_mod20_11(limit: int) -> np.ndarray:
    is_prime = np.ones(limit, dtype=np.bool_)
    is_prime[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if is_prime[i]:
            is_prime[i * i : limit : i] = False
    primes = np.nonzero(is_prime)[0]
    return primes[primes % 20 == 11].astype(np.int64)


@njit(parallel=True)
def batch_class_numbers_neg5p(primes: np.ndarray) -> np.ndarray:
    """Exact h(-5p) via reduced positive definite binary quadratic forms (a, b, c).

    Since D = -5p is a squarefree fundamental discriminant ≡ 1 (mod 4), every integer
    form with b^2 - 4ac = -5p is primitive and b is odd.
    """
    n = primes.shape[0]
    out = np.empty(n, dtype=np.int64)
    for idx in prange(n):
        abs_d = 5 * primes[idx]
        a_max = int(math.sqrt(abs_d / 3.0))
        h = 0
        for a in range(1, a_max + 1):
            four_a = 4 * a
            for b in range(1, a + 1, 2):
                num = b * b + abs_d
                if num % four_a == 0:
                    c = num // four_a
                    if c >= a:
                        if b == a or c == a:
                            h += 1
                        else:
                            h += 2
        out[idx] = h
    return out


def small_primes_excluding_5(q_max: int) -> list[int]:
    sieve = [True] * (q_max + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(q_max ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, q_max + 1, i):
                sieve[j] = False
    return [p for p, ok in enumerate(sieve) if ok and p != 5]


def main() -> int:
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[Pilot A] Device: {device} | Output dir: {OUT_DIR}")
    t0 = time.time()

    primes = sieve_primes_mod20_11(LIMIT)
    t1 = time.time()
    h_vals = batch_class_numbers_neg5p(primes)
    t2 = time.time()

    expected_small = {11: 4, 31: 4, 71: 4, 131: 12, 191: 4, 311: 4, 991: 28}
    p_to_h = {int(primes[i]): int(h_vals[i]) for i in range(min(30, len(primes)))}
    for p_chk, h_chk in expected_small.items():
        require(
            p_to_h.get(p_chk) == h_chk,
            f"Small-prime calibration failed at p={p_chk}: {p_to_h.get(p_chk)} != {h_chk}",
        )
    require(bool(np.all(h_vals % 4 == 0)), "Divisibility 4 | h(-5p) failed")

    dq_vals = h_vals // 4
    abs_d_vals = 5.0 * primes.astype(np.float64)
    l1_vals = (math.pi * h_vals.astype(np.float64)) / np.sqrt(abs_d_vals)
    print(f"[Exact h(-5p)] {len(primes)} primes (p < {LIMIT:,}) computed in {t2 - t1:.2f}s")

    n_mc = 1_000_000
    q_euler = 2000
    q_list = small_primes_excluding_5(q_euler)

    t3 = time.time()
    torch.manual_seed(20261205)
    batch_size = 200_000
    q_tensor = torch.tensor(q_list, dtype=torch.float32, device=device)
    inv_q = 1.0 / q_tensor
    gs_samples_list = []
    for start in range(0, n_mc, batch_size):
        bs = min(batch_size, n_mc - start)
        x_rad = torch.randint(0, 2, (bs, len(q_list)), device=device, dtype=torch.float32) * 2.0 - 1.0
        log_l = -torch.log1p(-x_rad * inv_q).sum(dim=1)
        gs_samples_list.append(torch.exp(log_l).cpu().numpy())
    gs_samples = np.concatenate(gs_samples_list)
    t4 = time.time()
    print(f"[Monte Carlo] Generated {n_mc:,} Granville-Soundararajan Euler products in {t4 - t3:.2f}s")

    mu_emp, sd_emp = float(np.mean(l1_vals)), float(np.std(l1_vals))
    log_l_emp = np.log(l1_vals)
    mu_log, sd_log = float(np.mean(log_l_emp)), float(np.std(log_l_emp))

    ks_normal = stats.kstest(l1_vals, "norm", args=(mu_emp, sd_emp))
    ks_lognorm = stats.kstest(l1_vals, "lognorm", args=(sd_log, 0.0, math.exp(mu_log)))
    ks_gs = stats.ks_2samp(l1_vals, gs_samples)

    candidates = [
        ("Normal (CLT Gaussian)", float(ks_normal.statistic), float(ks_normal.pvalue)),
        ("Log-Normal", float(ks_lognorm.statistic), float(ks_lognorm.pvalue)),
        ("Granville\u2013Soundararajan Random Euler Product (q!=5)", float(ks_gs.statistic), float(ks_gs.pvalue)),
    ]
    candidates.sort(key=lambda item: item[1])
    best_class = candidates[0][0]

    gamma_euler = 0.5772156649015329
    e_gamma = math.exp(gamma_euler)
    log_log_d = np.log(np.log(abs_d_vals))

    grh_upper = 2.0 * e_gamma * log_log_d * (5.0 / 6.0)
    grh_lower = (math.pi ** 2 / (12.0 * e_gamma * log_log_d)) * (5.0 / 4.0)
    upper_ratio = l1_vals / grh_upper
    lower_ratio = l1_vals / grh_lower

    level_counts = {str(k): int(np.sum(dq_vals == k)) for k in range(1, 11)}
    level1_primes = [int(p) for p in primes[dq_vals == 1]]
    max_dq_idx = int(np.argmax(dq_vals))
    min_l_idx = int(np.argmin(l1_vals))
    max_l_idx = int(np.argmax(l1_vals))

    report = {
        "pilot": "A_5p_class_number_asymptotics",
        "limit": LIMIT,
        "num_primes": int(len(primes)),
        "level1_primes": level1_primes,
        "small_level_counts": level_counts,
        "max_dq": {"p": int(primes[max_dq_idx]), "dq": int(dq_vals[max_dq_idx]), "h": int(h_vals[max_dq_idx])},
        "empirical_L1_stats": {
            "mean": mu_emp,
            "std": sd_emp,
            "skew": float(stats.skew(l1_vals)),
            "kurtosis": float(stats.kurtosis(l1_vals)),
            "min": float(l1_vals[min_l_idx]),
            "min_p": int(primes[min_l_idx]),
            "max": float(l1_vals[max_l_idx]),
            "max_p": int(primes[max_l_idx]),
        },
        "gs_mc_stats": {
            "n_samples": n_mc,
            "q_max": q_euler,
            "mean": float(np.mean(gs_samples)),
            "std": float(np.std(gs_samples)),
            "skew": float(stats.skew(gs_samples)),
            "kurtosis": float(stats.kurtosis(gs_samples)),
        },
        "universality_ranking": [
            {"name": n, "ks_stat": ks, "p_value": pv} for n, ks, pv in candidates
        ],
        "best_universality_class": best_class,
        "grh_stress_test": {
            "min_ratio_to_lower": float(np.min(lower_ratio)),
            "max_ratio_to_upper": float(np.max(upper_ratio)),
            "lower_violations": int(np.sum(l1_vals < grh_lower)),
            "upper_violations": int(np.sum(l1_vals > grh_upper)),
        },
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))

    ax = axes[0, 0]
    ax.scatter(primes, dq_vals, s=2, alpha=0.35, color="#1f77b4", label=r"$\Delta q(p)=h(-5p)/4$")
    ax.scatter(primes[dq_vals == 1], dq_vals[dq_vals == 1], s=40, color="red", zorder=5, label="Level-1 (5 primes)")
    p_grid = np.linspace(11, LIMIT, 500)
    ax.plot(p_grid, np.sqrt(5 * p_grid) / (4 * math.pi) * mu_emp, color="black", lw=1.5, ls="--", label=r"Mean $\propto \sqrt{5p}$")
    ax.set_title(r"Hodge Level $\Delta q(p) = h(-5p)/4$ for $p < 10^6$")
    ax.set_xlabel("p")
    ax.set_ylabel(r"$\Delta q(p)$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    bins = np.linspace(0, 4.5, 90)
    ax.hist(l1_vals, bins=bins, density=True, alpha=0.45, color="#1f77b4", label=r"Empirical $L(1,\chi_{-5p})$")
    x_grid = np.linspace(0.05, 4.5, 400)
    ax.plot(x_grid, stats.norm.pdf(x_grid, mu_emp, sd_emp), "r--", lw=1.5, label=f"Normal (KS={ks_normal.statistic:.4f})")
    ax.plot(x_grid, stats.lognorm.pdf(x_grid, sd_log, 0, math.exp(mu_log)), "g:", lw=1.8, label=f"Log-Norm (KS={ks_lognorm.statistic:.4f})")
    gs_hist, _ = np.histogram(gs_samples, bins=bins, density=True)
    ax.plot(0.5 * (bins[:-1] + bins[1:]), gs_hist, "k-", lw=1.8, label=f"GS Random Euler (KS={ks_gs.statistic:.4f})")
    ax.set_title("Dirichlet L-Value Distribution Comparison")
    ax.set_xlabel(r"$L(1, \chi_{-5p})$")
    ax.set_ylabel("Density")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1, 0]
    ax.scatter(primes, l1_vals, s=2, alpha=0.3, color="#2ca02c", label=r"$L(1,\chi_{-5p})$")
    ax.plot(primes, grh_upper, "r-", lw=1.5, label="GRH Littlewood Upper (q=5 adj)")
    ax.plot(primes, grh_lower, "b-", lw=1.5, label="GRH Littlewood Lower (q=5 adj)")
    ax.set_title("Conditional GRH Littlewood Envelope Check")
    ax.set_xlabel("p")
    ax.set_ylabel(r"$L(1, \chi_{-5p})$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    ks_small = [int(k) for k in level_counts.keys()]
    vs_small = list(level_counts.values())
    ax.bar(ks_small, vs_small, color="#ff7f0e", alpha=0.8)
    ax.set_title(r"Frequency of Small Hodge Levels $\Delta q(p) \in \{1,\dots,10\}$")
    ax.set_xlabel(r"Hodge Level $\Delta q(p)$")
    ax.set_ylabel("Prime Count (p < 10^6)")
    ax.set_xticks(ks_small)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_PNG, dpi=160)
    plt.close(fig)
    print(f"[Saved] {OUT_JSON}\n[Saved] {OUT_PNG}\n[Elapsed] {time.time() - t0:.2f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
