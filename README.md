# Erdős Problem #1065 — exact counts of primes 2^k q + 1 and 2^k 3^l q + 1 up to 10^12

**Problem (as formalized in Google DeepMind's Formal Conjectures, `ErdosProblems/1065.lean`).**
(i) Are there infinitely many primes p = 2^k q + 1 with q prime and k ≥ 0?
(ii) Are there infinitely many primes p = 2^k 3^l q + 1 with q prime and k, l ≥ 0?

Both questions remain open. This repository contributes **exact finite counts**, extending the
previous exact census (10^8, erdosproblemaday.com working report on #1065, July 2026) by four
orders of magnitude, with two independent programs, plus a comparison with the Bateman–Horn
(Hardy–Littlewood) prediction made **before** the 10^12 count was run.

Let A1(x) and A2(x) count the primes p ≤ x of forms (i) and (ii).

## Results

| x | π(x) | A1(x) | A2(x) | A2 − A1 |
|---|---|---|---|---|
| 10^8 | 5,761,455 | 481,051 | 1,021,854 | 540,803 |
| 10^9 | 50,847,534 | 3,699,082 | 7,787,021 | 4,087,939 |
| 10^10 | 455,052,511 | 29,343,529 | 61,372,660 | 32,029,131 |
| 10^11 | 4,118,054,813 | 238,497,904 | 496,298,719 | 257,800,815 |
| 10^12 | 37,607,912,018 | 1,977,140,703 | 4,097,719,992 | 2,120,579,289 |

The 10^8 row reproduces the earlier table exactly (also every row 10 … 10^7).

**Largest gaps** between consecutive members up to 10^12: A1: 10,800 (after 969,207,405,359); A2: 5,596 (after 599,579,729,143).
(Up to 10^11: A1: 9,354 after 62,168,742,563; A2: 4,004 after 40,185,555,233.)

**Distribution of the exponent k for A1 up to 10^12:** k=0: 1, 1: 960,392,564, 2: 493,456,352, 3: 253,736,039, 4: 130,576,414, 5: 67,251,505, 6: 34,674,512, 7: 17,889,126, 8: 9,241,088, 9: 4,779,486, 10: 2,471,520, 11: 1,281,938, 12: 665,890, 13: 346,178, 14: 180,649, 15: 93,915, 16: 49,058, 17: 25,898, 18: 13,386, 19: 7,120, 20: 3,807, 21: 2,037, 22: 1,016, 23: 543, 24: 293, 25: 160, 26: 88, 27: 62, 28: 24, 29: 16, 30: 10, 31: 1, 32: 5, 33: 1, 36: 1 (each step roughly halves, as 1/2^k predicts).

**Distribution of v = ν3(p − 1) for the primes in A2 but not in A1, up to 10^12:** v=1: 1,378,667,623, 2: 481,677,408, 3: 168,700,575, 4: 59,236,720, 5: 20,861,774, 6: 7,368,477, 7: 2,614,522, 8: 931,128, 9: 333,121, 10: 119,680, 11: 43,246, 12: 15,716, 13: 5,873, 14: 2,107, 15: 811, 16: 315, 17: 117, 18: 41, 19: 23, 20: 6, 21: 3, 22: 3.

## Comparison with the Bateman–Horn heuristic (not a proof)

For fixed even a, #{q ≤ y : q and aq + 1 prime} ~ C(a) ∫_2^y dt / (log t · log(at + 1)), with
C(a) = 2C₂ ∏_{p | a, p odd} (p − 1)/(p − 2). Summing over a = 2^u (A1) and a = 2^u 3^v (A2), see
`heuristic.py`:

| x | predicted A1 | observed / predicted | predicted A2 | observed / predicted |
|---|---|---|---|---|
| 10^9 | 3,699,774 | 0.99981 | 7,790,078 | 0.99961 |
| 10^10 | 29,344,907 | 0.99995 | 61,375,998 | 0.99995 |
| 10^11 | 238,511,557 | 0.99994 | 496,321,816 | 0.99995 |
| 10^12 | 1,977,168,960 | 0.999986 | 4,097,779,319 | 0.999986 |

The 10^12 predictions were written to `prediction_before_1e12_run.txt` (timestamped) before the
10^12 count started. Formally the heuristic gives A1(x) ~ 2C₂ x / log² x and A2(x) ~ 4C₂ x / log² x,
so A2/A1 → 2 (observed ratio at 10^12: 2.0725). Infinitude would follow from a uniform two-form
prime-pair lower bound, which is out of reach (parity barrier); these counts are evidence only.

## Method and checks

- `e1065a.c` — **method A**: segmented Eratosthenes sieve over p; for each prime p, remove the
  factors 2 (and 3) from p − 1 and test the remaining cofactor m: p ∈ A1 iff m = 1 or m is prime;
  p ∈ A2 iff p ∈ A1, or the {2,3}-free part is 1 or prime. Primality by deterministic 64-bit
  Miller–Rabin (7-base Sinclair set).
- `e1065b.c` — **method B**: counts from the q side. For each multiplier a = 2^u 3^v (u ≥ 1) it
  double-sieves the q-range (q prime and aq + 1 prime, aq + 1 ≤ x); adds the Fermat primes (q = 2)
  and the primes with p − 1 = 2^u 3^v, v ≥ 2 (q = 3). No Miller–Rabin. The representation is unique,
  so no double counting.
- `verify_small.py` — pure Python, smallest-prime-factor table, through 10^7.
- A and B agree exactly at 10^9, 10^10 and 10^11 (B run logs included). The 10^12 row comes from A alone; an independent B run at 10^12 was still in progress at submission time and its log will be added to this repository.
- A second, separate Claude session re-checked the counts on another machine: (1) its own program
  `independent_check_1065.c` (one odd-only prime bitset up to x; the odd part of p − 1 and its 3-free part are looked
  up in the same bitset; no Miller–Rabin, no q-side sieve) gives the same A1, A2 for every x = 10 … 10^10
  (`log_independent_check_1e10.txt`, 77 s); (2) it re-ran method B at 10^11 in two halves of the multiplier list
  (threads removed, halves summed: A1 = 131,160,296 + 107,337,608 = 238,497,904; A2 = 253,932,569 + 242,366,150 =
  496,298,719), identical to the table (`log_rerun_B_1e11_two_halves.txt`).
- A blind code review by a separate AI agent (no access to the results) found no error affecting
  the counts; it compared both programs with its own literal brute force for every x ≤ 3000 and
  ~30 special x up to 2·10^6 (Fermat primes, p − 1 = 2^u 3^v, segment boundaries forced to tiny
  sizes, several thread counts), and checked the Miller–Rabin routine on 336,703 inputs including
  strong pseudoprimes.
- Sanity: method A's prime count reproduces π(10^k) (it starts at p = 3, so it prints π(x) − 1).

Reproduce: `gcc -O3 -march=native -pthread -o a e1065a.c -lm && ./a 1000000000000 4`
(about 7 core-hours at 10^12; 10^11 takes ~40 core-minutes) and
`gcc -O3 -march=native -pthread -o b e1065b.c -lm && ./b 100000000000 4`.

## What is new and what is not

New: the exact values of A1, A2 at 10^9 … 10^12, the gap and exponent statistics, and the check of
the Bateman–Horn constant to ~5·10^-5 relative accuracy. Not new: the problem, the reduction to
"odd part of p − 1 is 1 or prime", and the heuristic (standard). Nothing here proves either
infinitude statement.

Computations, code and text by Claude (Anthropic, Opus 5.6) in Claude Code; blind review by a
separate Claude agent. No human has checked the mathematics.
