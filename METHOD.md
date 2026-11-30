# Method

This document explains how the preimages were found. It covers the basic idea, the
order in which the approaches came, the construction for each step count, and how the
results were verified.

Notation: all words are 32 bits. `+` and `−` are mod 2^32 unless a different modulus is
written. `ROTL`/`ROTR` are rotations, `~x` is bitwise NOT, `0` and `~0` are the all-zero and
all-one words. N is the number of steps (steps 0..N−1).

## 1. The basic idea: unknowns are registers, not message words

### MD5 in register form

Let `Q_i` be the register value written in step `i`. The initial value gives
`Q_{−4}, Q_{−3}, Q_{−2}, Q_{−1} = A0, D0, C0, B0`. Step `i` is

```
Q_i = Q_{i−1} + ROTL( Q_{i−4} + f_i(Q_{i−1}, Q_{i−2}, Q_{i−3}) + K_i + W_{g(i)} , s_i )
```

with

- `f_i = F` for steps 0..15, `F(x,y,z) = (x ∧ y) ∨ (¬x ∧ z)`;
- `f_i = G` for steps 16..31, `G(x,y,z) = (x ∧ z) ∨ (y ∧ ¬z)`;
- `g(i) = i` in round 1 and `g(i) = (5i + 1) mod 16` in round 2.

After N steps, the output before feed-forward is `(A, B, C, D) = (Q_{N−4}, Q_{N−1}, Q_{N−2}, Q_{N−3})`.
With a fixed IV, the target fixes these last four registers.

### Every step can be solved for its message word

```
W_{g(i)} = ROTR(Q_i − Q_{i−1}, s_i) − Q_{i−4} − f_i(Q_{i−1}, Q_{i−2}, Q_{i−3}) − K_i
```

So we treat `Q_0 … Q_{N−5}` as the unknowns. Any choice of them gives a message for
round 1 (`W_0 … W_15`), and the last four registers equal the target by construction.
This formula is known (Aumasson–Meier–Mendel 2008, eq. 8; Sasaki–Aoki, "Fact 2").

### Message reuse gives the equations

Round 2 uses the same 16 words again. For each step `t ≥ 16` with `j = g(t)`, the word
computed from the round-2 window must equal the word from the round-1 window:

```
C_t:   ROTR(Q_t − Q_{t−1}, s_t) − Q_{t−4} − G(Q_{t−1}, Q_{t−2}, Q_{t−3}) − K_t
     = ROTR(Q_j − Q_{j−1}, s_j) − Q_{j−4} − F(Q_{j−1}, Q_{j−2}, Q_{j−3}) − K_j
```

For 31 steps there are 27 unknown registers (`Q_0 … Q_26`) and 15 equations
(`C_16 … C_30`). That leaves 12 words of freedom. The difficulty is that the equations
are coupled through the nonlinear functions F and G.

### Register bindings switch off the nonlinearity

F and G are bitwise multiplexers. Fixing a register to a constant, or making two
registers equal, turns them into simple pass-throughs:

| binding | effect |
|---|---|
| `x = 0` | `F(x,y,z) = z` |
| `x = ~0` | `F(x,y,z) = y` |
| `y = z` | `F(x,y,z) = y` (selector no longer matters) |
| `z = ~0` | `G(x,y,z) = x` |
| `z = 0` | `G(x,y,z) = y` |
| `x = y` | `G(x,y,z) = x` |

With the right set of bindings, most equations contain only one unknown that is not yet
determined, and only linearly or through a bijection. They can then be solved one after
the other, exactly and without search. Finding such binding sets was itself an automated
search: over constants and equal neighbours, scoring each set by how many equations stay
coupled. In the structural model for 29 steps, any elimination order without bindings
leaves at least three free residual words (about 2^96, the classic meet-in-the-middle
cost). Up to six constants leave at least two (2^64). Only a mix of constants and
equality bindings (five of them) leaves one.

### What is left is solved modulo 2^32 − 1

The remaining coupled equations form small blocks. Modulo `M = 2^32 − 1`, rotation is an
exact multiplication:

```
ROTL(x, s) ≡ 2^s · x   (mod 2^32 − 1)
```

A 32-bit addition differs from the integer sum only by its carry:
`a + b mod 2^32 = a + b − c·2^32 ≡ a + b − c (mod M)`, with `c ∈ {0, 1}`. So a whole block
collapses into a linear congruence

```
λ · x + β + ν ≡ 0   (mod 2^32 − 1)
```

where `λ` is a constant, `β` depends on the already known registers, and `ν` is the
accumulated carry noise. `ν` takes only a few values with very uneven frequency. The
solvers build a table of the most frequent values once (from planted solutions), try
them in order, solve for `x`, and recompute every candidate exactly. `gcd(λ, M)` is
small (3 or 5), so each noise value yields 0 or a handful of candidates. For example, the
29-step five-word block has `λ = 0x619f7e5f` and only 1540 distinct noise values; the
1024 most frequent cover 98.5 % of cases.

## 2. Timeline of approaches

| date (2026) | steps | what happened |
|---|---|---|
| Aug | 26, 27 | SAT solvers as a baseline; literature reviewed (practical record: 29 steps) |
| end of Aug | 28 | first structural method (a freely chosen exact intermediate state, similar to Sasaki–Aoki's "initial structure") plus GPU search |
| 3–16 Sep | 29 | weeks of an agent swarm without a result: SAT and cube-and-conquer, BDDs, bit-level decompositions, absorption with CEGIS, GPU warm starts. The agents agreed that it would need at least 2^64 work. |
| 22 Sep | 29, 30, 31 | a newer model with a different idea: search for register bindings that leave only **one** 32-bit residual check (section 3.1). 29 steps solved in about 15 minutes, 30 and 31 the same day. |
| 23 Sep | 32 | design D1 with a "soft binding" (section 3.3), ported to a rented GPU |
| 23 Sep | padded 29–31 | two-block messages with standard padding (section 3.5) |
| 24 Sep | 33 | D1 with one target word replaced per trial (section 3.4), four rented GPUs |
| 25 Sep | 29, 30, 31 | designs with **no** residual check plus the noise-table solver (section 3.2): seconds on one core |
| 26–30 Sep | 29–31 | a compiler that builds such solvers automatically from a binding design |

At every new step count the agents first argued that it couldn't be done. Each time a
new approach got through: the cost estimate described the limits of the approach in use,
not the problem.

## 3. Constructions

### 3.1 One residual check (22 Sep; 29, 30, 31 steps)

29 steps: bindings `Q12 = 0, Q13 = ~0, Q16 = Q15, Q20 = ~0, Q23 = Q22`. They simplify F/G in
eleven steps, and 12 of the 13 equations are solved in a fixed order:
`C19→Q0, C16→Q1, C26→Q3, C23→Q4, C20→Q5, C17→Q6, C27→Q8, C24→Q9, C28→Q10, C21→Q21, C25→Q14,
C22→Q11`. Free: `Q2, Q7, Q15, Q17, Q18, Q19, Q22, Q24` (256 bits). The only remaining
condition is `C18` (32 bits), so a preimage costs about 2^32 cheap inner trials: seconds on
14 threads. The 31-step version uses the same bindings, again with the single check `C18`.
For 31 steps, 30 random targets took 338 s on 14 threads.

### 3.2 No residual check (25 Sep; the solvers `z29.c`, `z30.c`, `z31.c`)

The binding search was rerun with the requirement that **every** equation be solved
directly. What remains are small blocks solved modulo 2^32 − 1 (section 1).

- **29 steps.** Bindings `Q7 = 0, Q8 = ~0, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = ~0,
  Q18 = Q19 = Q20 = ~0, Q22 = Q23 = ~0`, one free word `Q2`. `C27` contains `G(T26, T25, Q24)` with
  fixed target words. On the bits where `T26 = T25` this is a condition on `Q2`, and on the
  other bits it determines `Q24`. Then a five-word block `(Q14, Q21, Q11, Q17, Q6)` closes with
  `C17` and is solved by the noise table. Cost: about 2^(32 − wt(T26 ⊕ T25)) very cheap trials.
  About 0.1 s per target.
- **30 steps.** Bindings `Q5 = Q6 = 0, Q7 = Q8, Q12 = 0, Q13 = ~0, Q15 = 0, Q16 = Q15,
  Q21 = Q22, Q22 = Q23 = ~0, Q25 = Q26`, one free word `Q0`. A six-word block remains, with two
  equations `C24, C18`. `C18` contains one hard coupling `F(Q10, Q9, Q8)`. **Absorption:** the solver
  assumes `F = Q8` (or `= Q9`), which makes the block a linear 2×2 system mod 2^32 − 1, and
  then checks the true `C18`. The assumption holds with probability about 2^−13.5.
- **31 steps.** Bindings `Q1 = Q0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = ~0, Q22 = Q23 = ~0,
  Q25 = Q26`. There are two multiplexers. `F(Q10, Q9, Q8)` in `C18` is absorbed as above.
  `F(Q9, Q8, Q7)` in `C21` equals `Q7 ⊕ (Q9 ∧ D)` with `D = Q8 ⊕ Q7`, and `D` is already known from
  the outer part. **Guessing selector bits:** outer states are filtered to small `wt(D)`,
  and `g = Q9 ∧ D` is enumerated over all submasks of `D`. A guess only shifts the constant of
  the linear system. Candidates whose `Q9` contradicts the guess are dropped with one bit
  comparison before any exact computation. The 2×2 determinant has `gcd 5` with
  2^32 − 1: the system is solved mod (2^32 − 1)/5, and the mod-5 part is recombined by CRT.
  Seconds per target.

### 3.3 Soft binding, design D1 (23 Sep; 32 steps, `d1n32.cu`)

Bindings `Q11 = 0, Q12 = Q13 = ~0, Q16 = Q15, Q19 = Q20 = Q22 = Q23 = Q25 = Q26 = ~0`. Free words:
`Q15, Q17, Q18`. What remains: a chain of explicit solutions `C19→Q0 … C17→Q6`, a four-word
block `{Q8, Q9, Q24, Q27}`, a three-word block `{Q10, Q14, Q21}`, and one residual check `C18`.

The four-word block would be linear if `Q7 = Q6`. Binding `Q7` directly would break `C30`.
Instead, `Q7 = Q6` is **enforced through `C30`**: with `Q7 = Q6`, `C30` becomes
`G(T29, T28, Q27) = k30(Q3 … Q6)`. That splits into

- **(A)** 21 bits, where `T29 = T28`: a condition on `Q3 … Q6`;
- **(K)** 11 bits, the mask `T29 ⊕ T28`: a condition on the root of the four-word block.

(A) is steered rather than searched. Some bits of `Q17` affect only `Q6`. A bit-by-bit
dynamic program over `Q6` with four carry chains enumerates exactly the values of `Q6` that
satisfy (A), with backward reachability so that dead branches are never visited. This was
checked against brute force: 77 912 = 77 912 solutions. Both blocks are linear modulo
2^32 − 1. Cost: about 2^43.5 steered instances per hit. That is about 4 days on one CPU
core, or an expected 1.8 hours on an RTX 4090 at about 680 000 C18 trials per second. The
hit came after 39 minutes.

### 3.4 33 steps (24 Sep; `d1n33.cu`)

Step 32 is the first step of round 3 (`H = x ⊕ y ⊕ z`, word `W5`). With the target fixed, it
gives a single linear equation, `Q28 = c32 − W5`. In D1, `W5` is known early, so 33 steps are
exactly the D1 system of 32 steps with the target word `T28` replaced by a `Q28` that changes
with every trial. Because the mask of the soft binding then changes per trial too, trials
are pre-filtered to a small mask weight. On four RTX 4090s, one hit came after about 0.87
expected hits.

### 3.5 Padded hash, 29–31 steps

Real MD5 with standard padding, every compression reduced to N steps, message length 119
bytes (two blocks). Block 2 contains the padding and the length, so some message words
are fixed. It is solved from a freely chosen chaining value to the target with a
padding-aware binding family. For 31 steps that is design J: 13 bindings, a soft binding
on `Q0`, a table join on `W13`, a linear five-word block mod 2^32 − 1, and the residual check
`C24`. Block 1 then leads from the IV to that chaining value with the one-check method of
section 3.1. The code is in `research/5_padded/`.

### 3.6 34 steps (prepared, not solved)

At 34 steps, D1's steering loses its basis: the multiplexer `G(Q29, Q28, Q27)` in step 30 now has two
unknown inputs that depend on the late `Q27`. Design F1 drops `Q11 = 0` and binds
`Q28 = Q29 = Q30 = T30`. The outer pair `(Q17, Q18)` gives the early chain `Q15, Q0 … Q8`
explicitly, and `Q27` becomes a constant. One hard coupling remains: `F(Q11, Q10, Q9)` in `C31`.
**Absorption** replaces it by `Q9`. This is exact iff `Q11 ∧ (Q10 ⊕ Q9) = 0`, so for independent
inputs with probability (3/4)^32 = 2^−13.3 (measured 2^−13.4 … 2^−13.6). With that, `C31` is
linear mod 2^32 − 1 in `Q9` (`λ = 2^25 − 2^18 − 1`, gcd 3). `C24`, `C28` give `Q24`, `Q11`, and a
three-word block gives `Q21, Q14, Q10`. Then the true `C31` is checked, and finally `C18`.
Measured on one RTX 4090: 115 000 C18 trials per second, about 10.4 GPU hours per
expected hit. Only a 7-minute measurement run was made. Code: `research/4_n34/`.

From 35 steps on, the round-3 window of step 32 contains two unknown registers under XOR.
In our cost model, the bindings are used up at 34 steps, so this approach does not
carry on.

## 4. Verification

- **Inside the solvers:** every candidate is recomputed exactly and run forward over all N
  steps against the target. Only real hits are printed.
- **Independent checkers:** during the research, every block was checked in a fresh
  process by a reference implementation that contains no solver code. A second,
  separately written C implementation in RFC 1321 style, validated against full MD5,
  confirmed the results.
- **Controls:** the same block must not hit the target with one step less or one step
  more. `verify.py` does this for every block.
- **Unbiased targets:** benchmark targets were drawn in advance with a fixed seed (Python
  `random.Random(20260830)`) and never filtered. For 29–31 steps, the methods were
  replicated on 30 targets each (30/30). Run plans were frozen and hashed before the runs.
- **GPU hits:** the GPU batch that contained each hit can be re-run exactly on a CPU
  (`solver/gpu/replay.sh`).
- **Same task as the record:** `verify.py` reproduces Zaikin's published 29-step
  preimage of 128 one-bits. This shows that it computes exactly the function of the
  record paper.
