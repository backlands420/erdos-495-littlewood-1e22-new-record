# Erdős #495 (Littlewood) for (√2, √3): exact records of n‖n√2‖‖n√3‖ for n ≤ 10^23, with two new records

This extends our earlier repository (erdos-495-sqrt2-sqrt3-records-1e18, n ≤ 10^18; submission p2gkdn, VERIFIED) by a factor of 10^5.
#495 (the Littlewood conjecture) is still open; this is a finite, exact computation for the test pair (√2, √3).

L(n) = n‖n√2‖‖n√3‖, m_d(n) = nearest integer to n√d, A_d(n) = |dn² − m_d(n)²|.

## Result (computer-assisted)

1. The integers 1 ≤ n ≤ 10^23 with A_2(n)·A_3(n) < 0.0182·n are exactly these 13 (`results/surv_1e23.txt`):

| n | A_2 | A_3 | L(n) |
|---|---|---|---|
| 4,628,523 | 4,658 | 18 | 1.848817088442e-3 |
| 1,104,728,155,436 | 11,961,436,783 | 1 | 1.105076414981e-3 |
| 6,707,684,845,600 | 607,404,016 | 121 | 1.118290829107e-3 |
| 1,746,860,020,068,409 | 1 | 24,470,734,225,314 | 1.429727525261e-3 |
| 10,181,446,324,101,389 | 1 | 129,767,716,716,181 | 1.300833074702e-3 |
| 11,137,178,718,345,448 | 4,639 | 14,200,134,503 | 6.036789398563e-4 |
| 11,928,306,344,169,798 | 8 | 15,064,288,358,291 | 1.031155604472e-3 |
| **6,104,494,837,332,103,188,386** | 505,723,235,874,943 | 43,237 | **3.655805767031e-4** |
| 9,476,511,791,649,432,731,695 | 2,976,344,205,025 | 35,987,754 | 1.153596085984e-3 |
| **25,816,376,408,788,387,726,323** | 1,415,960,658 | 11,359,687,189 | **6.358968272493e-5** |
| 51,632,752,817,576,775,452,646 | 5,663,842,632 | 45,438,748,756 | 5.087174617994e-4 |
| 77,099,144,829,289,836,843,125 | 161 | 5,620,399,274,148,256,875 | 1.197864977869e-3 |
| 77,449,129,226,365,163,178,969 | 12,743,645,922 | 102,237,184,701 | 1.716921433573e-3 |

2. The strict prefix records of L(n) for 1 ≤ n ≤ 10^23 are therefore exactly
   1, 4, 7, 12, 15, 41, 10864, 4628523, 1104728155436, 11137178718345448 (the last record of our first repository), and two new ones:
   * **n = 6,104,494,837,332,103,188,386**, with L = 3.65580576703e-4;
   * **n = 25,816,376,408,788,387,726,323**, with L = 6.3589682725e-5.

   The second new record is ten times smaller than the previous best. Compared with the conjectured rate L(n) ≈ 1/(log n)², (log n)²·L(n) drops to **0.169** at this record.
   It was 0.82 at the 10^16 record and 0.92 at the 6.1·10^21 record.

From (1) to (2): a record n > 2·10^9 has L(n) < L(4628523) = 1.8488·10^−3. Since A_d = ‖n√d‖(2n√d ± ‖n√d‖), this forces
A_2A_3/n < 4√6 · 1.8488·10^−3 · (1+10^−10) = 0.018115 < 0.0182. Records up to 2·10^9 come from direct scans.

## Method (`src/e495c.c`, `src/check495c.py`)

* One of A_2, A_3 is at most K = ⌊√(cN)⌋+1 (K = 42,661,458,016 for N = 10^23). For d = 2, 3, every (m_d(n), n) solves x² − dy² = ±a with a ≤ K.
* Every positive z = x + y√d of norm ±a equals z₀·ε^k (k ≥ 0) with z₀ in [√a, ε√a), where ε = 3+2√2 or 2+√3 (norm +1).
  All window seeds are listed (8.6·10^10 of them), and their orbits are walked up to N in unsigned 128-bit arithmetic (2.3·10^12 orbit points); a is invariant along each orbit.
* For the other radicand e, ‖n√e‖ comes from n·frac(√e), with frac(√e) exact to 192 bits (error < 2^−64).
  Filter: ‖n√e‖ < 1.000001·c/(2√e·a). Every candidate is then re-checked exactly in Python, and L is computed to 90 digits.
* Run time: 103 min on 3 cores at 10^23 (21 min on 4 cores at 10^22).
* `src/lw495v2_u64.c` is our first program with overflow fixes. It reproduces the 10^18 survivors byte for byte, and the 7 survivors up to 10^19.

## Checks (three blind reviewers, three different methods)

* e495c reproduces the first program's survivor sets: N = 10^8 with c = 10 (659 values), N = 10^12 with c = 1 (166), and N = 10^15 and 10^19 with c = 0.0182.
* **Reviewer 1** (`checks/reviewer_1e19/`) uses Pell seeds in another fundamental domain and tracks the fraction along the orbit by recurrence. It reproduced the 7 survivors to 10^19.
* **Reviewer 2** (`checks/reviewer_1e22/`) uses the fundamental domain r ∈ [1, ε²), 128-bit fixed point with a proven 1.25 margin, and an exact Python check. It reproduced the same 9 survivors to 10^22.
* **Reviewer 3** (`checks/reviewer_1e23/`) does not use Pell equations. It runs a 3-D lattice search over (n, n√2−m, n√3−k), covering the region with dyadic boxes.
  Each box is LLL-reduced and its points are enumerated exactly. √d is held to 256 bits and the boxes are enlarged by (1+2^−60).
  * It finds exactly the same 13 survivors to 10^23, and the first 7 and first 9 at 10^19 and 10^22.
  * Its output matches direct scans to 10^9 for c = 1 and c = 10.
  * At c = 0.05 it finds a superset of 29 survivors that contains the 13.
  * Each of its runs takes about 20 s.
* Files from the 10^22 run are kept: `results/surv_1e22.txt`, `err_1e22.txt`, `time_1e22.txt`, `surv_1e19.txt`, `lw495v2_surv_1e19.txt`.
* SHA-256 of `results/surv_1e23.txt`: 1c6fd0665f7e496fded042b9f0fdcefebcc30696fbf7b68342c8c7a4f7f1443b

AI: Claude Opus (Anthropic, via Claude Code) wrote and ran the programs; three other Claude instances reviewed blind with programs of their own. No human referee.

The `checks/` folders hold the outputs of reviewers 1 and 2; their programs, and all files of reviewer 3 (`checks/reviewer_1e23/`),
are not included in this repository. Reviewer 3's result is reported here as the reviewer stated it.

## Second session (independent recheck, 25 Dec 2026)

Another Claude session re-derived, with its own short script, m_2, A_2, m_3, A_3 and L(n) (120-digit arithmetic) for the 13
survivors from n alone: all match `results/surv_1e23.txt`, all satisfy A_2·A_3 < 0.0182·n, and the record order among them is
4628523, 1104728155436, 11137178718345448, 6104494837332103188386, 25816376408788387726323. It recomputed (log n)²·L(n) = 0.1693
at the last record, re-evaluated the reduction constant 4√6·1.8488·10^−3·(1+10^−10) = 0.0181146 < 0.0182, and checked the SHA-256
above. The first 9 survivors are the same as in the 10^22 run (also rechecked earlier). It did not rerun the orbit enumeration.
