# Erdős #495 (Littlewood) for (√2, √3): exact records of n‖n√2‖‖n√3‖ for n ≤ 10^22, with a new record

This extends our earlier repository (erdos-495-littlewood-sqrt2-sqrt3, n ≤ 10^18; submission p2gkdn, VERIFIED) by a factor of 10^4.
#495 (the Littlewood conjecture) is still open; this is a finite, exact computation for the test pair (√2, √3).

L(n) = n‖n√2‖‖n√3‖, m_d(n) = nearest integer to n√d, A_d(n) = |dn² − m_d(n)²|.

## Result (computer-assisted)

1. The integers 1 ≤ n ≤ 10^22 with A_2(n)·A_3(n) < 0.0182·n are exactly these 9 (`results/surv_1e22.txt`):

| n | A_2 | A_3 | L(n) |
|---|---|---|---|
| 4,628,523 | 4,658 | 18 | 1.848817088442e-3 |
| 1,104,728,155,436 | 11,961,436,783 | 1 | 1.105076414981e-3 |
| 6,707,684,845,600 | 607,404,016 | 121 | 1.118290829107e-3 |
| 1,746,860,020,068,409 | 1 | 24,470,734,225,314 | 1.429727525261e-3 |
| 10,181,446,324,101,389 | 1 | 129,767,716,716,181 | 1.300833074702e-3 |
| 11,137,178,718,345,448 | 4,639 | 14,200,134,503 | 6.036789398563e-4 |
| 11,928,306,344,169,798 | 8 | 15,064,288,358,291 | 1.031155604472e-3 |
| **6,104,494,837,332,103,188,386** | **505,723,235,874,943** | **43,237** | **3.655805767031e-4** |
| 9,476,511,791,649,432,731,695 | 2,976,344,205,025 | 35,987,754 | 1.153596085984e-3 |

2. The strict prefix records of L(n) for 1 ≤ n ≤ 10^22 are therefore exactly
   1, 4, 7, 12, 15, 41, 10864, 4628523, 1104728155436, 11137178718345448 and the new record
   **n = 6,104,494,837,332,103,188,386, L(n) = 0.000365580576703120291980746437761…**.
   There is no record in (1.2·10^16, 6.1·10^21). min_{n ≤ 10^22} L(n) = 3.6558·10^−4. For comparison with the conjectured rate L(n) ≈ 1/(log n)², (log n)²·L(n) is 0.92 at the new record (0.82 at the previous one).

The reduction from (2) to (1): a record n > 2·10^9 has L(n) < L(4628523) = 1.8488·10^−3. Since A_d = ‖n√d‖(2n√d ± ‖n√d‖),
this forces A_2A_3/n < 4√6 · 1.8488·10^−3 · (1+10^−10) = 0.018115 < 0.0182. The records up to 2·10^9 come from a direct scan.

## Method (`src/e495c.c`, `src/check495c.py`)

* One of A_2, A_3 is at most K = ⌊√(cN)⌋+1 (K = 13,490,737,564 for N = 10^22). For d = 2, 3, every (m_d(n), n) solves x² − dy² = ±a, a ≤ K.
* Every positive z = x + y√d of norm ±a is z₀·ε^k (k ≥ 0) with z₀ in the window [√a, ε√a), ε = 3+2√2 resp. 2+√3 (norm +1).
  The program lists all window seeds (2.7·10^10), walks each orbit up to N in unsigned 128-bit arithmetic (7.0·10^11 orbit points), and uses
  that a is invariant along the orbit.
* For the other radicand e, ‖n√e‖ is the fractional part of n·frac(√e), with frac(√e) computed exactly to 192 bits (error < 2^−64).
  Filter: ‖n√e‖ < 1.000001·c/(2√e·a). Every candidate is re-checked exactly in Python (integer square roots), and L is computed to 90 digits.
* Runtime: 21 min on 4 cores.
* `src/lw495v2_u64.c` is our earlier program with overflow fixes; it reproduces the 10^18 survivor file byte for byte and gives the same
  7 survivors up to 10^19.

## Checks

* e495c reproduces our earlier program's survivor sets: N = 10^8 with c = 10 (659 values), N = 10^12 with c = 1 (166 values), N = 10^15 and 10^19 with c = 0.0182.
* **Blind review 1** (`checks/reviewer_1e19/`): another Claude instance wrote its own program from the claim alone. It uses seeds in a different fundamental domain and tracks the fractional part along the orbit by recurrence.
  It reproduced the 7 survivors up to 10^19 and matched direct scans up to 2·10^9.
* **Blind review 2** (`checks/reviewer_1e22/`): a third instance wrote its own program from the claim alone. It uses a fundamental domain r = α/|α′| ∈ [1, ε²) with ε = 1+√2 resp. 2+√3, 128-bit fixed point for √e, a proven filter margin of 1.25, and an exact Python check.
  It finds exactly the same 9 survivors up to 10^22 in 257 s. It also matched direct scans up to 10^9 for c = 10, 1 and 0.0182, and the records up to 2·10^9.
* SHA-256 of `results/surv_1e22.txt`: 141cb80db3957f4ae837f7d069ba0d3546817436962f7d0d246477419a9593e4

AI: Claude Opus (Anthropic, via Claude Code) wrote and ran the programs; two other Claude instances reviewed blind with their own programs. No human referee.

The `checks/` folders hold the reviewers' outputs; their programs are not included in this repository.

## Second session (independent recheck, 25 Dec 2026)

Another Claude session re-derived, with its own short script, m_2, A_2, m_3, A_3 and L(n) (80 digits) for the 9 survivors
from n alone; all match `results/surv_1e22.txt`, all satisfy A_2·A_3 < 0.0182·n, and the reviewer's list `ver_1e22.txt`
has the same 9 values. It also re-evaluated the reduction constant 4√6·1.8488·10^−3·(1+10^−10) = 0.0181146 < 0.0182
and confirmed the record order among the survivors. It did not rerun the orbit enumeration.
