# Research code

This is the code behind the results, in the order the methods were developed. It is
research code, kept as it was used in Sep 2026: terse, with comments that refer to
internal names (step numbers, binding labels). See [`../METHOD.md`](../METHOD.md) for
the explanation. The only change: in a few Python helper scripts, absolute paths were
replaced with relative ones.

Every C file builds with `gcc -O2 -march=native -fopenmp file.c -lm`. Files that include
CUDA code (`*.cu`, or `.c` files that `#include` one) build on a CPU with
`g++ -O2 -x c++ -DEMU`, and on a GPU with `nvcc -O3 -arch=native`. Usage lines are at
the top of each file. All of the checks named below were re-run on 29 Nov 2026 from this
folder.

## 1_one_check: one residual check (22 Sep 2026; 29–31 steps)

| file | content |
|---|---|
| `elimc.c`, `elimc2.c`, `elimc3.c` | search for register bindings: tries sets of constants and equal neighbours and reports how many equations stay coupled |
| `construct.py`, `construct_n.py` | Python prototype of the construction: solves all equations except the residual check `C18` and confirms that the relaxed run reaches the target (2000/2000, 1000/1000) |
| `n29_single_check.c`, `n3x_single_check.c` | the solvers (about 2^32 cheap inner trials per preimage; `n3x` handles 30 and 31 steps). `n3x_single_check` 31 is also block 1 of the padded results |
| `indep_md5_steps.c` | separate RFC-1321-style implementation of step-reduced MD5, used as a second independent checker |

## 2_no_check: no residual check (25 Sep 2026; the fast solvers)

| file | content |
|---|---|
| `padm8.c`, `padm9.c` | design search over binding sets, with a cost model for what remains. `padm8` recognizes blocks that are linear mod 2^32 − 1 and can be solved directly; `padm9` adds the cost of "guessing selector bits" |
| `z29_proto.py`, `z30_proto.py`, `z31_proto.py` | formula checks: random instances must satisfy every equation the design solves (3000/3000) |
| `noise5.py`, `noise30.py`, `noise31.py` | measure the carry-noise distribution of each linear block mod 2^32 − 1 |

The solvers themselves are `../solver/z29.c`, `z30.c`, `z31.c`.

## 3_d1: soft binding, design D1 (23–24 Sep 2026; 32 and 33 steps)

| file | content |
|---|---|
| `code/d1proto.c` | prototype of the D1 construction |
| `code/d1noise.c` | carry-noise tables for the four- and three-word blocks |
| `code/d1search.c` | CPU search (the first version, before the GPU port) |
| `code/d1cpu.c`, `code/d1n33cpu.c` | CPU builds of the GPU model code (OpenMP) for 32 and 33 steps |
| `code/witness_d1.c` | rebuilds the 32-step preimage from six words: `witness_d1 fff93bff fbefbf7e 00104001 abfc02fd cb0a1408 72128123` |
| `code/d1finish.c` | for one consistent instance, solves the three-word block by brute force and prints all registers and the `C18` residual (a cross-check of the linear solver) |
| `gpu/d1gpu2.cu` | the GPU search that found the 32-step hit (same file as `../solver/gpu/d1n32.cu`) |
| `gpu/d1gpu4.cu` | later version of the same search, used by the CPU builds |
| `gpu/d1n33.cu` | the 33-step search (same file as `../solver/gpu/d1n33.cu`) |

## 4_n34: 34-step 1-block unpadded compression (prepared, not run to a hit)

The design and GPU search code are implemented and throughput-tested. On 24 Sep 2026 only a 7-minute rate measurement was executed, without running to a hit.

- **Design F1:** the D1 bindings without `Q11 = 0`, plus `Q28 = Q29 = Q30 = T30` (the first target
  register). One hard coupling remains, `F(Q11, Q10, Q9)` in `C31`. It is **absorbed** (`F := Q9`,
  then checked exactly), which holds with probability about 2^−13.5.
- **Measured on one RTX 4090:** about 115 000 C18 trials per second (`wmax` 10–11, noise
  tables 16/32), `bad = 0`, unbiased partial hits. That gives an expected **10.4 GPU hours
  per hit**, about 4–6 USD at rental prices of Sep 2026.
- **Target:** the same benchmark target as for 32 and 33 steps (state
  `569fae40d764447e70ada721c2af1a70`, digest `57c2f3a76010126e6e8a62ba38044d80`). It is set
  in `host_consts()` of `gpu/n34abs.cu` (four words) and can be changed there.

| file | content |
|---|---|
| `n34f1.c` | design F1: `check` mode tests all solved equations on random instances (0 failures in 2000) |
| `check_f1_windows.py` | checks the window formulas of F1 against direct MD5 steps (22 windows × 20 000 sets, 0 mismatches) |
| `n34abs2.c` | CPU version of the absorption search |
| `gpu/n34abs.cu` | the GPU search used for the measurement |
| `gpu/n34abs2.cu` | the same with precomputed solve offsets (same results; GPU rate not measured) |
| `gpu/dumpnoise.c`, `gpu/noise_*.txt` | carry-noise tables (the file name gives the table sizes) |

Run on a GPU, for example for 10 hours:

```
nvcc -O3 -arch=native -o n34abs gpu/n34abs.cu
cd gpu && ../n34abs 34001 0 1000000 256 1024 128 11 36000 noise_16_32.txt 6f7fc0
```

Lines starting with `HIT` contain the block. Check it with
`python3 ../../verify.py --block <hex> --steps 34 --target 57c2f3a76010126e6e8a62ba38044d80`.

From 35 steps on, the structure changes: the round-3 window of step 32 contains two
unknown registers under XOR, and in our cost model the bindings are used up. That is the
open problem beyond 34.

## 5_padded: the whole hash with padding (23 Sep 2026; 29–31 steps)

Two-block messages of 119 bytes. Block 2 (which holds the padding and the length) is
solved first, from a freely chosen chaining value to the target. Block 1 then leads from
the IV to that chaining value with `../1_one_check/n3x_single_check` (or
`n29_single_check` for 29 steps).

| file | content |
|---|---|
| `n29/n29pad.c`, `n29/n29pad_proto.py` | block-2 solver for 29 steps, and its algebra self-test (300/300) |
| `n30/n30pad.c`, `n30/solve_q21.c` | block-2 solver for 30 steps, and the search for its constant `Q21` |
| `n31/j31.c`, `n31/j31g.c` | design J for 31 steps (fixed target, and target as a parameter) |
| `n31/j31w.c` | rebuilds block 2 from four words: `j31w witness 0 dffffffd bdb04298 5312c829 0` |
| `n31/finish_hit.py` | runs block 1 for a block-2 hit and assembles the message |
| `n31/md5_reduced_padded.py` | step-reduced padded MD5, used as checker |
