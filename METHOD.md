# Method

This document explains how the step-reduced MD5 preimages were found: the register parameterization, algebraic solver constructions from 17 to 34 steps, padded Merkle–Damgård extensions, and verification methodology.

Notation: all words are 32 bits. `+` and `−` are modulo `2^32` unless another modulus is written. `ROTL`/`ROTR` are 32-bit rotations, `~x` is bitwise NOT, `0` and `~0` are the all-zero and all-one 32-bit words, and `N` is the number of compression steps (`0..N−1`).

## 1. Core Algebraic Framework

### MD5 in Register Form

Let `Q_i` be the register value written in step `i`. The initial value fixes `Q_{−4}, Q_{−3}, Q_{−2}, Q_{−1} = A0, D0, C0, B0`. Step `i` computes:

```
Q_i = Q_{i−1} + ROTL( Q_{i−4} + f_i(Q_{i−1}, Q_{i−2}, Q_{i−3}) + K_i + W_{g(i)} , s_i )
```

with:
- `f_i = F` for steps `0..15`, `F(x, y, z) = (x ∧ y) ∨ (¬x ∧ z)`;
- `f_i = G` for steps `16..31`, `G(x, y, z) = (x ∧ z) ∨ (y ∧ ¬z)`;
- `f_i = H` for steps `32..47`, `H(x, y, z) = x ⊕ y ⊕ z`;
- `g(i) = i` in round 1, `g(i) = (5i + 1) mod 16` in round 2, and `g(i) = (3i + 5) mod 16` in round 3.

After `N` steps, the pre-feed-forward working state is `(A, B, C, D) = (Q_{N−4}, Q_{N−1}, Q_{N−2}, Q_{N−3})`. With a fixed IV, adding `(A0, B0, C0, D0)` mod `2^32` gives the post-feed-forward digest; conversely, subtracting the IV mod `2^32` maps any 128-bit digest target uniquely to `(Q_{N−4}, Q_{N−1}, Q_{N−2}, Q_{N−3})`.

### Solving Steps for Message Words

Every step `i` can be inverted for its message word:

```
W_{g(i)} = ROTR(Q_i − Q_{i−1}, s_i) − Q_{i−4} − f_i(Q_{i−1}, Q_{i−2}, Q_{i−3}) − K_i
```

Treating `Q_0 … Q_{N−5}` as the unknowns guarantees by construction that round 1 defines `W_0 … W_15` and the final four registers hit the target.

### Message Reuse Equations

From step `16` onward, each step `t ≥ 16` reuses a message word `W_{g(t)}` from round 1 (or from an earlier round-2 step `t2` with `g(t2) = g(t)`):

```
C_t:   ROTR(Q_t − Q_{t−1}, s_t) − Q_{t−4} − f_t(Q_{t−1}, Q_{t−2}, Q_{t−3}) − K_t
     = ROTR(Q_j − Q_{j−1}, s_j) − Q_{j−4} − f_j(Q_{j−1}, Q_{j−2}, Q_{j−3}) − K_j
```

For `N = 31`, there are 27 unknown registers (`Q_0 … Q_26`) and 15 reuse equations (`C_16 … C_30`), leaving 12 words of freedom coupled through `F` and `G`.

### Register Bindings

`F` and `G` are bitwise multiplexers. Constraining selected registers to constants (`0`, `~0`) or equal neighbors collapses them to pass-throughs:

| Binding | Effect |
|---|---|
| `x = 0` | `F(x, y, z) = z` |
| `x = ~0` | `F(x, y, z) = y` |
| `y = z` | `F(x, y, z) = y` (selector `x` eliminated) |
| `z = ~0` | `G(x, y, z) = x` |
| `z = 0` | `G(x, y, z) = y` |
| `x = y` | `G(x, y, z) = x` (selector `z` eliminated) |

Automated binding searches look for small binding sets that collapse most equations into explicit single-pivot steps and leave only small coupled blocks.

### Linearization Modulo `2^32 − 1`, Carry Noise, and CRT

Modulo `M = 2^32 − 1`, 32-bit rotation is exact multiplication:

```
ROTL(x, s) ≡ 2^s · x   (mod 2^32 − 1)
```

A 32-bit addition differs from the integer sum only by a single-bit carry `c ∈ {0, 1}` (`a + b mod 2^32 ≡ a + b − c (mod M)`). Coupled blocks therefore reduce to linear congruences:

```
λ · x + β + ν ≡ 0   (mod 2^32 − 1)
```

where `λ` is constant, `β` depends on already-determined outer registers, and `ν` is the accumulated carry noise. Because `ν` concentrates on a small set of frequent values, solvers tabulate the top `K` noise values (global or conditioned on upper operand bits), solve for `x`, and check candidates against the exact 32-bit equations. When `d = gcd(λ, 2^32 − 1) > 1` (e.g., `d = 3` or `d = 5`), the system is solved modulo `M / d` and lifted modulo `d` via the Chinese Remainder Theorem (CRT).

## 2. Constructions by Step Count

### 2.1 17–28 Steps: Kernel-Free Plans and `2×2` Cores (`qcomp`)

Measured across 120 targets (10 per step count) on 1 CPU core of an Intel Xeon E5-2650 v2 using our automated solver compiler `qcomp`:

- **17–22 steps (no bindings needed):** `Q_0 … Q_11` are free; every equation `C_t` (`t = 16..N−1`) solves explicitly backward for `Q_{t−4}` with `W_{g(t)}` containing only free words. Every outer choice directly yields a preimage (median 2.4–3.2 ms per target).
- **23–27 steps (kernel-free with bindings):** `W_15` (`C_22`) introduces cycles, which register bindings break completely so no linear core remains (medians 2.4–5.8 ms except N23 at 32.8 ms due to target-dependent condition bits).
- **28 steps (`2×2` core mod `2^32 − 1`):** Leaves a `2×2` core `(Q_18, Q_21)` on `(C_22, C_25)` with one guessed coupling, solved in median **45.1 ms** (10/10 targets).

### 2.2 29–31 Steps: Single-Check Sweep vs. Zero-Residual (`z29.c`, `z30.c`, `z31.c`)

#### Single-Check Construction (Early Method, `research/1_one_check/`)

Bindings `Q12 = 0, Q13 = ~0, Q16 = Q15, Q20 = ~0, Q23 = Q22` resolve 12 of 13 equations at N29 (and 14 of 15 at N31) explicitly, leaving `Q2, Q7, Q15, Q17, Q18, Q19, Q22, Q24` free and only a single 32-bit residual check `C18`. Each preimage costs `~2^32` cheap trials (30/30 replication targets in 148 s / 160.6 s / 337.6 s on 14 threads for N29 / N30 / N31; all 90 blocks verified in `replication/`).

#### Zero-Residual Construction (`solver/z29.c`, `z30.c`, `z31.c`, and `qcomp`)

By requiring every equation to be solved without a `2^32` residual check, small coupled blocks are solved directly mod `2^32 − 1`:

- **29 steps (`z29.c`):** Bindings `Q7 = 0, Q8 = ~0, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = ~0, Q18 = Q19 = Q20 = ~0, Q22 = Q23 = ~0`, leaving `Q2` free. `C27` splits on `T26 ⊕ T25` to constrain `Q2` and solve `Q24`; a 5-word block `(Q14, Q21, Q11, Q17, Q6)` closes on `C17` via carry-noise table (`λ = 0x619f7e5f`, 1,024 entries cover 98.5%). Median 0.14 s (`z29`) / 0.032 s (`qcomp`) across 30 random targets on 1 Xeon E5-2650 v2 core.
- **30 steps (`z30.c`):** Bindings `Q5 = Q6 = 0, Q7 = Q8, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = Q15, Q21 = Q22 = Q23 = ~0, Q25 = Q26` leave `Q0` free and a 6-word block `(C24, C18)` with one coupling `F(Q10, Q9, Q8)`. **Absorption** substitutes `F := Q8` (exact with probability `~2^−13.5`), turning the block into a `2×2` linear system mod `2^32 − 1`, followed by exact verification of `C18`. Median 1.42 s (`z30`) / 0.088 s (`qcomp`) across 30 random targets.
- **31 steps (`z31.c`):** Bindings `Q1 = Q0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = ~0, Q22 = Q23 = ~0, Q25 = Q26` leave two multiplexers: `F(Q10, Q9, Q8)` in `C18` (absorbed as above) and `F(Q9, Q8, Q7) = Q7 ⊕ (Q9 ∧ D)` in `C21` where `D = Q8 ⊕ Q7` is already known from the outer state. **Selector-bit guessing** filters outer states to small `wt(D)` (`≤ 6`), enumerates `g = Q9 ∧ D` over all submasks of `D` (shifting only the linear constant), prunes invalid `Q9` candidates with a single bitwise test, and solves the `2×2` system (`gcd(det, 2^32 − 1) = 5`) by CRT. Median **3.47 s** (`z31`) / **3.55 s** (`qcomp`) across 30 random targets on 1 core (168.9–196.9 CPU-s total vs. 4,726 CPU-s for the 14-thread single-check sweep, ~26× less CPU time).

### 2.3 32–33 Steps on GPU: Design `D1` (`solver/gpu/d1n32.cu`, `d1n33.cu`)

- **32 steps (`D1`):** Bindings `Q11 = 0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0`, leaving `Q15, Q17, Q18` free. A **soft binding** `Q7 = Q6` is enforced through `C30`: `G(T29, T28, Q27) = k30(Q3 … Q6)` splits into `(A)` 21 bits where `T29 = T28` (steered bit-by-bit via a 4-carry dynamic program over `Q17`/`Q6`) and `(K)` 11 bits (`T29 ⊕ T28`, constraining the 4-word block root `Q27`). Both the 4-word block `{Q8, Q9, Q24, Q27}` and 3-word block `{Q10, Q14, Q21}` are linear mod `2^32 − 1`, leaving residual `C18`. Cost: `~2^43.5` steered trials per hit (~38.6 min on 1 RTX 4090 for the benchmark hit).
- **33 steps (`D1`):** Step 32 (`H(Q31, Q30, Q29)` with `W5`) yields `Q28 = c32 − W5` linearly. In `D1`, `W5` is determined early, so 33 steps reuse `D1` with `T28` replaced by the per-trial `Q28` (pre-filtered to small `wt(T29 ⊕ Q28)`). Solved once for the fixed benchmark target in 48 min on 4 RTX 4090s (~0.87 expected hits in round 2).

### 2.4 33 Steps on CPU for Arbitrary Targets: Design `N33-T` (`solver/n33t/`)

To remove `D1`'s target-dependent `(K)` mask wall (`2^(32 + |Mg|)` trials) and avoid fixed-target compilation limits, `N33-T` drops `Q7 = Q6` and uses:

```
Q11 = 0,  Q12 = Q13 = ~0,  Q16 = Q15,
Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0,
Q28 = Q29 (= target word A)
```

Setting `Q28 = Q29` collapses the step-30 multiplexer `G(Q29, Q28, Q27) = Q29` to a constant, so `C30` solves `Q7` directly with **zero target mask `(K)`**:

1. Outer DFS over `(Q0, Q18, Q17)` enumerates exact solutions to `C19` using a backward reachability table, with `Q15` derived from `C32` and `Q1..Q7` along an explicit chain emitted from the equation DAG (`emit_c.c`).
2. An SSE4.1 popcount filter scans free `Q17` bits for `wt(Q6 ^ Q7) ≤ W0` (default `W0 = 8`).
3. The 4-word block `{C24, C27, C28, C31} → {Q8, Q9, Q24, Q27}` guesses `G = Q8 ∧ (Q7 ⊕ Q6)` via Gray-code stepping and 8-lane SSE4.1 checks with class-conditioned carry-noise tables mod `2^32 − 1`.
4. The 3-word block `{C21, C22, C25} → {Q10, Q14, Q21}` solves mod `2^32 − 1` with class-conditioned noise tables, followed by exact `C18` verification and forward 33-step MD5 confirmation.

Measured on a 2013 Xeon E5-2697 v2: **187,200–199,800 `C18` trials/s per core** (`2.25–2.40M/s` on 12 cores), i.e., **6.0–6.4 core-hours per solution** (~30–32 min mean on 12 cores). Across four pre-committed random targets `SHA-256("q8-n33t-ziel-20260929-i")[:16]`, three (`z01` in 17.4 min on 11 cores, `z02` in 3.2 min on 12 cores, `z03` in 39.0 min on 12 cores) succeeded and are verified in `preimages.json`, while `z04` timed out at 20 min (`2.82 × 10^9` trials).

### 2.5 Full Merkle–Damgård Padded MD5 (29–31 Steps)

- **2-block (119 bytes, `research/5_padded/`, `padded_preimages.json`):** Block 2 contains `0x80`, zeros, and the 64-bit length `952` (`W13..W15` constrained) and is solved first from a free chaining value `CV` to the target; block 1 then maps `IV → CV − IV`. At 31 steps, **design `J`** uses 13 bindings, a soft binding on `Q0` (`≤ 2` zero bits), a `W13` padding-byte table join, a linear 5-word block mod `2^32 − 1`, and residual `C24`, solving **6/7 targets** on CPU at 0 USD (30–1,425 s on 8–16 threads for block 2; 1 target timed out at 60 min on 8 threads). Automated planning (`qsuche`) also solves 2-block N29 (3/3) and N30 (6/6) cold on CPU.
- **1-block (55 bytes, `padded_preimages.json`):** `qsuche` solves 1-block padded MD5 directly up to **30 steps** on CPU: 3/3 random targets at N29 (47.7–53.4 s on 36 cores) and 1/3 at N30 (522.5 s on 24 cores; 2/3 timed out at 600 s where the outer 8-bit `P13` condition yielded no valid configuration).

### 2.6 34 Steps: Design `F1` (Prepared, Not Solved, `research/4_n34/`)

At 34 steps, `D1`'s steering breaks because `G(Q29, Q28, Q27)` in `C30` depends on two late unknowns. **Design `F1`** drops `Q11 = 0` and binds `Q28 = Q29 = Q30 = T30`, leaving one hard coupling `F(Q11, Q10, Q9)` in `C31`, which is **absorbed** (`F := Q9`, holding with probability `(3/4)^32 ≈ 2^−13.3`, measured `2^−13.4 … 2^−13.6`) and checked exactly before `C18`. Measured on one RTX 4090: **115,000 `C18` trials/s**, or **~10.4 GPU-hours per expected hit** (only a 7-minute measurement run was performed). Beyond 34 steps, step 32's round-3 XOR window couples two unknown registers and exhausts the available bindings in this model.

## 3. Verification

- **Independent reference verifier (`verify.py`):** Zero-dependency Python 3 implementation of `md5_compress` and `md5_padded`.
- **Self-tests:** Full 64-step MD5 reproduces RFC 1321 test vectors and `hashlib.md5`; 29-step compression reproduces Zaikin's published all-ones preimage (`Table 4`, 2026 preprint).
- **Negative controls:** Every verified compression and padded preimage is checked against both `N−1` / `N+1` step counts and a 1-bit input flip (`flip_bit0`), ensuring none spuriously hit the target.
- **GPU replay:** `solver/gpu/replay.sh` re-runs the exact GPU batches containing the 32- and 33-step `D1` hits on a single CPU core (73 s and 184 s).
