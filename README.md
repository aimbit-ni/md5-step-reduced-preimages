# Preimages for Step-Reduced MD5

Verified preimages and portable C11 CPU solvers (Linux `x86_64` / `arm64`, macOS, Windows WSL2) for step-reduced MD5 across three distinct settings:

1. **1-block unpadded compression (`md5-compress`, 64 B):** 29–33 steps (plus 17–28 step algebraic compiler benchmarks).
2. **1-block padded full hash (`padded_full_hash`, 55 B, RFC 1321):** 29–30 steps.
3. **2-block padded full hash (`padded_full_hash`, 119 B, RFC 1321):** 29–31 steps.

## Quickstart (Verify & Solve Live on Your Own Target)

Requires only `python3` (standard library) and a C11 compiler (`cc`, `gcc`, or `clang`). `solve.py` compiles into your system temp folder (`/tmp`, never writing binaries into the repo) and checks every recovered preimage with `verify.py` (`N ± 1` and 1-bit-flip negative controls).

```bash
# Verify RFC 1321, Zaikin's published N29 hit, and all 155 stored preimages (< 0.1 s)
python3 -B verify.py

# Solve LIVE on your own string or fresh OS randomness
python3 -B solve.py --steps 31 --target-text "your-own-test-2026"       # 31-step compression (~1.6 s med, 1 core)
python3 -B solve.py --steps 29 --random                                 # 29-step compression (~0.03 s med, 1 core)
python3 -B solve.py --setting 1blk-padded --steps 30 --target-text "hi" # 30-step 55 B padded full hash (~16 s med, 8T)
python3 -B solve.py --setting 2blk-padded --steps 31 --target-text "hi" # 31-step 119 B padded full hash (~117 s med, 8T)
python3 -B solve.py --steps 33 --target-text "hi" --threads 8           # 33-step compression (N33-T Bit-DP, ~242 s med, 8T)
```

`verify.py` self-tests against RFC 1321 (`64 steps = hashlib.md5`) and Zaikin's published 29-step all-ones preimage, verifies all **37 compression-function preimages** in [`preimages.json`](preimages.json), all **28 padded preimages** in [`padded_preimages.json`](padded_preimages.json), and all **90 replication blocks** in [`replication/`](replication/) (**155/155 total**).

## Unified Apple M1 Max Benchmark (`5/5` Identical Random Targets)

Every primary C11 solver is benchmarked on the identical pre-committed 5-target set `T_i = SHA-256("iacr-2026-bench-i")[:16]` (`i = 0..4`) on Apple M1 Max (ARM64 NEON, `clang -O3 -std=c11 -pthread`), with all recovered preimages archived and verified in `preimages.json` and `padded_preimages.json`:

| Setting | Steps | Published Baseline | Primary C11 Solver | Threads | Solved | Median CPU Time (Min–Max) |
|---|---:|---|---|---:|---:|---|
| 1-block unpadded (`64 B`) | 29 / 64 | Zaikin (SAT): 904 core-days | [`solver/z29.c`](solver/z29.c) | 1T | **5 / 5** | **`0.029 s` med** (`0.028–0.030 s`) |
| 1-block unpadded (`64 B`) | 30 / 64 | — | [`solver/z30.c`](solver/z30.c) | 1T | **5 / 5** | **`0.38 s` med** (`0.25–0.62 s`) |
| 1-block unpadded (`64 B`) | **31 / 64** | — | [`solver/z31.c`](solver/z31.c) | 1T | **5 / 5** | **`1.64 s` med** (`0.30–2.43 s`) |
| 1-block unpadded (`64 B`) | **33 / 64** | — | [`solver/n33t/n33t_bitdp.c`](solver/n33t/n33t_bitdp.c) | 8T | **5 / 5** | **`241.68 s` med** (`29.55–2,607.36 s`) |
| 1-block padded (`55 B`) | **30 / 64** | — | [`solver/md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c) | 8T | **5 / 5** | **`16.00 s` med** (`5.78–42.72 s`) |
| 2-block padded (`119 B`) | **31 / 64** | — | [`solver/md5_2blk_padded_n31.c`](solver/md5_2blk_padded_n31.c) | 8T | **5 / 5** | **`117.21 s` med** (`32.90–560.67 s`) |

## Summary of Results

### 1. 1-Block Unpadded Compression (`md5-compress`, 64 B, 17–33 steps)

One raw 64-byte block (512 free bits), standard MD5 IV (`67452301 efcdab89 98badcfe 10325476`), no padding, feed-forward included (see [Task Definition & Target Conventions](#task-definition--target-conventions)):

| Steps | Primary Solver / Scope | Solved | Hardware | Measured Time / Cost |
|---:|---|---:|---|---|
| 17–27 | `qcomp` kernel-free algebraic plans *(benchmark)* | 110 / 110 (10 per N) | 1T Xeon E5-2650 v2 | `2.4–5.8 ms` med (`N=23`: `32.8 ms`) |
| 28 | `qcomp` 2×2 core mod `2^32 − 1` *(benchmark)* | 10 / 10 | 1T Xeon E5-2650 v2 | `45.1 ms` med (`59.3 ms` max) |
| 29 | [`solver/z29.c`](solver/z29.c) (`qcomp`: `0.032 s` 1T Xeon, `30/30`) | **5 / 5** (+ `30 / 30` Xeon) | 1T Apple M1 Max | **`0.029 s` med** (`0.14 s` on 1T Xeon) |
| 30 | [`solver/z30.c`](solver/z30.c) (`qcomp`: `0.088 s` 1T Xeon, `30/30`) | **5 / 5** (+ `30 / 30` Xeon) | 1T Apple M1 Max | **`0.38 s` med** (`1.42 s` on 1T Xeon) |
| **31** | [`solver/z31.c`](solver/z31.c) (`qcomp`: `3.55 s` 1T Xeon, `30/30`) | **5 / 5** (+ `30 / 30` Xeon) | 1T Apple M1 Max | **`1.64 s` med** (`3.47 s` on 1T Xeon) |
| 32 | [`solver/n32_1blk_cpu.c`](solver/n32_1blk_cpu.c) (`d1-bitdp` + `kfree`) | **3 / 3** (`2` `wt=20` CPU + `1` `wt=11`) | Apple M1 Max CPU | `0.015 s` 1T slice recovery; `kfree` uniform `2^{45.28}` |
| **33** | [`solver/n33t/n33t_bitdp.c`](solver/n33t/n33t_bitdp.c) (`N33-T` + Fused Bit-DP) | **5 / 5** (+ `4 / 4` `z01`–`z04`) | 8T Apple M1 Max | **`241.68 s` med** (`6.39M C18/s` peak; `z04` `146.18 s`, 0 USD) |
| 34 | Design `F1` (`research/4_n34/`), **prepared only** | Not run to a hit | 1 RTX 4090 (7-min rate run) | `115,000 C18/s` (~10.4 GPU-hours expected per hit) |

Previously published practical baseline for comparison: O. Zaikin (CP 2024; Constraints 2026) reached 29 steps in 4 days 17 hours on 192 CPU cores (904 core-days) via parameterized SAT.

Notes on datasets:
- **17–28 steps (`qcomp`):** Measured across 120 targets (10 per N) on 1 core of an Intel Xeon E5-2650 v2 (vs. CaDiCaL 1.5.3 SAT: 19.92 s median at N27, 0/2 at 60 s for N28). The automated solver compiler is published separately in [`aimbit-ni/qcomp`](https://github.com/aimbit-ni/qcomp).
- **29–31 steps (`solver/z29.c`–`z31.c`, `replication/`):** Across 30 unbiased random targets (`Random(20260830)`), total 1-core CPU time for `z31` / `qcomp` is 168.9–196.9 s (~26× less CPU time than the 337.6 s on 14 threads = 4,726 CPU-s of `n3x_single_check.c`). All 90 single-check replication blocks (30 per N) are in [`replication/`](replication/).
- **33-step arbitrary-target CPU (`N33-T` & Fused Bit-DP):** `z01`–`z04` were fixed deterministically in advance as `SHA-256("q8-n33t-ziel-20260929-i")[:16]` (pre-feed-forward working state). All four (`z01` 17.4 min / 11 Xeon cores, `z02` 3.2 min / 12 Xeon cores, `z03` 39.0 min / 12 Xeon cores, and `z04` 146.18 s / 8 Apple M1 Max threads) are verified in `preimages.json`. Fusing Stage-2 forward carry-automaton reachability (`FWD_Q6[216][256]`, 55 KB L1 LUT) directly into Stage-1 signed-digit DFS in `solver/n33t/n33t_bitdp.c` pushes 8-thread Apple M1 Max throughput to **`6.39M C18/s` peak** and **`3.07M–4.18M C18/s`** across `z01`–`z04`.
- **32-step 1-block CPU (`n32_1blk_cpu.c`) & historical `D1` GPU:** `solver/n32_1blk_cpu.c` provides both upgraded `D1` carry-automaton Bit-DP (`O(2^{32 + wt(T28 ^ T29)})`, re-recovering the `57c2f3a7...` witness from its outer slice in `0.015 s` on 1 CPU core) and target-independent `(K)`-free Engine B (`O(2^{45.28})` uniformly across all targets, including two new verified `wt(T28 ^ T29) = 20` CPU witnesses in `preimages.json`). `solver/gpu/replay.sh` also replays the historical `D1` batches on 1 CPU core (73 s for N32, 184 s for N33).

### 2. 1-Block & 2-Block Padded Full Hash (`padded_full_hash`, 55 B and 119 B, 29–31 steps)

Standard RFC 1321 IV and padding (`0x80 || 0…0 || 64-bit little-endian bit length`), every compression truncated to `N` steps with feed-forward after every block:

| Steps | Setting | Input Size | Solved | Hardware & Measured Time |
|---:|---|---:|---:|---|
| 29 | 1-block padded | 55 B | 3 / 3 | 36C CPU: `47.7–53.4 s`, 0 USD |
| **30** | 1-block padded ([`solver/md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c)) | 55 B | **5 / 5** (+ `6` prior) | 8T Apple M1 Max (NEON): **`16.00 s` med** (`5.78–42.72 s`; `28.92 s` med on 3T, 0 USD) |
| 29 | 2-block padded | 119 B | 4 / 4 | CPU: `< 1 min`, 0 USD |
| 30 | 2-block padded | 119 B | 7 / 7 | 36C CPU: `80.5–173.1 s`, 0 USD |
| **31** | 2-block padded ([`solver/md5_2blk_padded_n31.c`](solver/md5_2blk_padded_n31.c), Design `J`) | 119 B | **5 / 5** (+ `7` prior) | 8T Apple M1 Max (NEON): **`117.21 s` med** (`32.90–560.67 s`; `393.6 s` on 1T, 0 USD) |

`padded_preimages.json` contains **28 verified padded preimages**: 3 challenge 119-byte preimages (N29–N31), 11 random `SHA-256` 119-byte N31 preimages (`5/5` unified `iacr-2026-bench-0..4` + 6 prior replication targets), 3 1-block 55-byte N29 preimages, and 11 1-block 55-byte N30 preimages (`5/5` unified `iacr-2026-bench-0..4` + 5 prior `SHA-256` targets + 1 `e1_n30`).

## Task Definition & Target Conventions

The compression-function task matches O. Zaikin (CP 2024; Constraints 2026, Sect. 8.3):

- one 512-bit message block, all 512 bits free;
- standard RFC 1321 IV `67452301 efcdab89 98badcfe 10325476`;
- first `N` steps of the compression function (steps `0..N−1`);
- final feed-forward (`(a0+a, b0+b, c0+c, d0+d) mod 2^32`) retained, no padding;
- 128-bit digest match across all 128 bits.

Solver code and raw logs frequently store targets as the **pre-feed-forward** working state `(A, B, C, D)` (`state_le_hex` in `<4I` little-endian order). Converting between pre-feed-forward state and post-feed-forward digest is word-wise addition/subtraction of `(0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476)` modulo `2^32`. All `target_hex` fields in `preimages.json`, `padded_preimages.json`, and `replication/*.json` use post-feed-forward digests.

## Method Summary

Full derivations and per-step constructions are in [`METHOD.md`](METHOD.md):

1. **Register parameterization:** Treat step registers `Q_0 … Q_{N−5}` as unknowns instead of message words `W_0 … W_15`. Inverting each step yields `W_{g(i)}` directly, while the target fixes `Q_{N−4} … Q_{N−1}`.
2. **Reuse equations & register bindings:** From step 16 onward, round 2 reuses round 1's message words (`N − 16` equations `C_t`). Setting selected registers to `0`, `~0`, or equal neighbors collapses `F` and `G` multiplexers into pass-throughs, resolving most equations explicitly.
3. **Arithmetic mod `2^32 − 1`, carry-noise tables, and CRT:** Remaining coupled blocks collapse to linear congruences `λ · x + β + ν ≡ 0 (mod 2^32 − 1)` (since `ROTL(x, s) ≡ 2^s · x (mod 2^32 − 1)`), solved over ranked carry-noise tables `ν`, Chinese Remainder Theorem lifting when `gcd(λ, 2^32 − 1) > 1`, and selector-bit guessing (`z31.c`).
4. **Target-mask elimination at 33 steps (`N33-T`):** `D1` enforced `Q7 = Q6` via `C30`, creating a target-dependent mask `(K)` wall of weight `wt(T29 ^ T28)` (and `wt(T29 ^ Q28)` at 33 steps). `N33-T` instead binds `Q28 = Q29` (target word `A`), making `G(Q29, Q28, Q27) = Q29` constant and eliminating `(K)` for any target.

## Check It Yourself

Works out of the box on Linux (`x86_64` / `arm64`, GCC/Clang), macOS, and Windows WSL2:

```bash
python3 -B verify.py                                                    # checks RFC 1321 + Zaikin + all 155 preimages (< 0.1 s)
python3 -B solve.py --steps 31 --target-text "your-own-test-2026"       # live 31-step preimage on your own target
python3 -B solve.py --steps 29 --random                                 # live 29-step preimage on fresh os.urandom()
python3 -B solve.py --steps 31 <32 hex>                                 # 29, 30, 31 or 33 steps, any 128-bit hex target
python3 -B solve.py --setting 1blk-padded --steps 30 --target-text "hi" # live 30-step 55-byte padded full hash
python3 -B solve.py --setting 2blk-padded --steps 31 --target-text "hi" # live 31-step 119-byte padded full hash
python3 -B solve.py --steps 33 --target-text "hi" --threads 8           # live 33-step arbitrary-target CPU solver (N33-T Bit-DP)
solver/gpu/replay.sh 32                                                 # replay the 32-step GPU hit on 1 CPU core
solver/gpu/replay.sh 33                                                 # replay the 33-step GPU hit on 1 CPU core (~2 GB RAM)
```

For `N33-T` (`solver/n33t/`, portable ARM64 NEON + x86-64 SSE4.1 + scalar `n33t_bitdp.c` and `n33t_portable.c`), see [`solver/n33t/README.md`](solver/n33t/README.md).

## Files

| Path | Content |
|---|---|
| [`METHOD.md`](METHOD.md) | Algebraic constructions, `N33-T`, zero-residual, padded, `D1`, `F1`, and verification |
| [`verify.py`](verify.py) | Standalone zero-dependency verifier (RFC 1321 + Zaikin + all 155 preimages + negative controls) |
| [`preimages.json`](preimages.json) | 37 compression-function preimages (29–33 steps, including `5/5` unified M1 Max benchmark targets at N29, N30, N31, N33 + `4/4` `z01`–`z04` + 3 `N=32` witnesses) |
| [`padded_preimages.json`](padded_preimages.json) | 28 padded-hash preimages (2-block 119-byte N29–N31 + 1-block 55-byte N29–N30, including `5/5` unified M1 Max benchmark sets) |
| [`replication/`](replication/) | 90 verified compression preimages (30 random targets each for N29, N30, N31) |
| [`solve.py`](solve.py) | Compiles into `/tmp` and runs `z29.c`–`z31.c`, `n33t_bitdp.c`, `md5_1blk_padded_n30.c`, or `md5_2blk_padded_n31.c`, then verifies via `verify.py` |
| [`solver/`](solver/) | CPU solvers (`z29.c`–`z31.c`, `n32_1blk_cpu.c`, `md5_1blk_padded_n30.c`, `md5_2blk_padded_n31.c`, `n33t/`, `gpu/`) |
| [`solver/n33t/`](solver/n33t/) | Arbitrary-target 33-step CPU solvers (`n33t_bitdp.c`, `n33t_portable.c`, `n33t_laeufer.c`, `Makefile`, docs) |
| [`solver/gpu/`](solver/gpu/) | Fixed-target 32- and 33-step GPU solvers (`d1n32.cu`, `d1n33.cu`) and CPU `replay.sh` |
| [`research/`](research/) | Research prototypes, binding searches, noise tables, padded solvers, and prepared 34-step `F1` ([`research/README.md`](research/README.md)) |

## Related Repositories

- [`aimbit-ni/step-reduced-hash-preimages`](https://github.com/aimbit-ni/step-reduced-hash-preimages) — unified 44-family archive (696 verified preimages, 80 live solvers, single-file `mini_verify.py`)
- [`aimbit-ni/qcomp`](https://github.com/aimbit-ni/qcomp) — automated algebraic preimage solver compiler for step-reduced MD5 and MD4

## Citation

See [`CITATION.cff`](CITATION.cff) (or GitHub's *Cite this repository* button). To reference a specific result, cite the commit SHA:

```bibtex
@misc{ioannidis2026md5,
  title={Preimages for Step-Reduced {MD5}},
  author={Ioannidis, Nikolaos},
  year={2026},
  publisher={GitHub},
  howpublished={\url{https://github.com/aimbit-ni/md5-step-reduced-preimages}}
}
```

## License

MIT, see [`LICENSE`](LICENSE).
