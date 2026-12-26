# Erdős Problem #238: exact long runs of large prime gaps up to 10^14

R_D(X) = longest run of consecutive primes ≤ X whose adjacent gaps all exceed D. Finite data only.

| D | 10^10 | 10^11 | 10^12 | 10^13 | 10^14 |
|---|---|---|---|---|---|
| 2 | 265 | 326 | 409 | 476 | 565 |
| 4 | 135 | 181 | 217 | 256 | 290 |
| 6 | 69 | 94 | 114 | 123 | 149 |
| 8 | 67 | 67 | 81 | 109 | 120 |
| 10 | 44 | 58 | 69 | 80 | 101 |
| 12 | 34 | 43 | 51 | 58 | 76 |
| 14 | 34 | 38 | 43 | 51 | 65 |
| 16 | 29 | 34 | 40 | 49 | 65 |
| 18 | 21 | 31 | 34 | 39 | 49 |
| 20 | 19 | 26 | 30 | 36 | 46 |
| 30 | 14 | 17 | 21 | 24 | 28 |
| 40 | 10 | 14 | 15 | 18 | 22 |
| 50 | 8 | 10 | 12 | 15 | 17 |
| 60 | 7 | 8 | 10 | 11 | 14 |
| 80 | 5 | 6 | 7 | 9 | 11 |
| 100 | 4 | 6 | 7 | 8 | 9 |

A maximizing block for every D at 10^14 is in `logs/vb.txt`, each checked with sympy alone (every integer in the span tested). `logs/inf14.txt` gives inf R_D(x)/log x on [10^13, 10^14]; all 16 constants are larger than on [10^12, 10^13].

## Method and checks

- `code/pg3f.cpp` (primesieve 12.0 and AVX-512) makes one pass over the primes in 10,000 chunks of 10^10 (plus
  the next chunk, needed for triples at 10^14). `code/cmp.py` was used to check that on [0, 3·10^9] its output is
  identical to that of the programs behind our 10^13 tables. The 10^10 to 10^13 rows are reproduced exactly, and
  π(10^14) = 3,204,941,750,802.
- **Blind reviewer** (separate Claude instance, verdict CORRECT, programs in `check_reviewer/`): audited the chunk
  boundaries; recomputed 79 chunks with its own segmented sieve, no primesieve (all c and t files byte-identical);
  checked chunks 0 to 10000 for internal consistency; rebuilt the totals with its own combiner.
- **Second session** (before publishing): re-found the maximizing blocks for D = 2, 10, 50 and 100 at 10^14 with its own Miller–Rabin test (length, minimum gap and the two neighbouring gaps all as listed), and checked that the 10^13 column equals our earlier table.
- Not checked: the other chunks (about 99 %) were not re-sieved.

Raw chunk files: `chunks_gap14.tar.xz` (76 MB, not in the repository), SHA-256 7d442a0f0a06d8bd5f0bf31d7c7f0af85f0b68e7035f5d190a23429925a57117.

Tools: Claude Sonnet (Anthropic, via Claude Code) wrote and ran the programs. No human check is claimed.
