# Preimages for Step-Reduced MD5

Verified preimages and standalone solvers for step-reduced MD5 across three distinct settings:
1. **1-block unpadded compression (`md5-compress`, 64 B):** 29–33 steps (plus 17–28 step algebraic compiler benchmarks).
2. **1-block padded full hash (`padded_full_hash`, 55 B, RFC 1321):** 29–30 steps.
3. **2-block padded full hash (`padded_full_hash`, 119 B, RFC 1321):** 29–31 steps.

Included is a standalone, zero-dependency Python 3 verifier:

```bash
python3 verify.py     # checks RFC 1321, Zaikin N29, and all 122 preimages (< 0.1 s)
python3 solve.py      # compiles and runs a 1-core 31-step solver (128 one-bits)
```

`verify.py` self-tests against RFC 1321 (`64 steps = hashlib.md5`) and Zaikin's published 29-step all-ones preimage, verifies all **14 compression-function preimages** in [`preimages.json`](preimages.json), all **18 padded preimages** in [`padded_preimages.json`](padded_preimages.json), and all **90 replication blocks** in [`replication/`](replication/), and checks `N ± 1` step-count and 1-bit input-flip negative controls for every entry.

## Summary of Results

### 1. 1-Block Unpadded Compression (`md5-compress`, 64 B, 17–33 steps)

One raw 64-byte block (512 free bits), standard MD5 IV (`67452301 efcdab89 98badcfe 10325476`), no padding, feed-forward included (see [Task Definition & Target Conventions](#task-definition--target-conventions)):

| Steps | Method / Scope | Targets Solved | Hardware | Measured Time / Cost |
|---|---|---|---|---|
| 17–27 | `qcomp` kernel-free algebraic plans *(benchmark)* | 110 / 110 (10 per N) | 1 CPU core (Xeon E5-2650 v2) | 2.4–5.8 ms median (N23: 32.8 ms, max 6.41 s) |
| 28 | `qcomp` 2×2 core mod `2^32 − 1` *(benchmark)* | 10 / 10 | 1 CPU core (Xeon E5-2650 v2) | 45.1 ms median (max 59.3 ms) |
| 29 | Zero-residual (`solver/z29.c` / `qcomp`) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | 0.032 s (`qcomp`) / 0.14 s (`z29`) median on E5-2650 v2; 0.12 s `ff..ff` median on E5-2697 v2 |
| 30 | Zero-residual (`solver/z30.c` / `qcomp`) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | 0.088 s (`qcomp`) / 1.42 s (`z30`) median on E5-2650 v2; 0.77 s `ff..ff` median on E5-2697 v2 |
| **31** | Zero-residual (`solver/z31.c` / `qcomp`) | 30 / 30 random + `ff..ff`, `00..00` | 1 CPU core | **3.55 s** (`qcomp`) / **3.47 s** (`z31`) median on E5-2650 v2 (~26× less CPU time than the `2^32` single-check sweep); 7.7 s `ff..ff` median on E5-2697 v2 |
| 32 | Design `D1` (`solver/gpu/d1n32.cu`), fixed target | 1 random benchmark target | 1 rented RTX 4090 | 38.6 min (~0.56 USD); CPU replay 73 s |
| 33 | Design `D1` (`solver/gpu/d1n33.cu`), fixed target | 1 random benchmark target | 4 rented RTX 4090 | 48 min (~3.3 USD across rounds 1–2); CPU replay 184 s |
| **33** | **`N33-T`** (`solver/n33t/`), **arbitrary random targets** | **3 / 4** (`z01`–`z03`; `z04` timed out at 20 min) | 11–12 CPU cores (Xeon E5-2697 v2) | **3.2–39.0 min** wall (`z02` 3.2 min, `z01` 17.4 min, `z03` 39.0 min); **6.0–6.4 core-hours** (~30 min mean on 12 cores), 0 USD |
| 34 | Design `F1` (`research/4_n34/`), **prepared only** | Not run to a hit | 1 RTX 4090 (7-min rate run) | 115,000 `C18` trials/s (~10.4 GPU-hours expected per hit) |

Previously published practical baseline for comparison: O. Zaikin (CP 2024; Constraints 2026) reached 29 steps in 4 days 17 hours on 192 CPU cores (904 core-days) via parameterized SAT.

Notes on datasets:
- **17–28 steps (`qcomp`):** Measured across 120 targets (10 per N) on 1 core of an Intel Xeon E5-2650 v2 (vs. CaDiCaL 1.5.3 SAT: 19.92 s median at N27, 0/2 at 60 s for N28). The automated solver compiler is published separately in [`aimbit-ni/qcomp`](https://github.com/aimbit-ni/qcomp).
- **29–31 steps (`solver/z29.c`–`z31.c`, `replication/`):** Across 30 unbiased random targets (`Random(20260830)`), total 1-core CPU time for `z31` / `qcomp` is 168.9–196.9 s (~26× less CPU time than the 337.6 s on 14 threads = 4,726 CPU-s of `n3x_single_check.c`). All 90 single-check replication blocks (30 per N) are in [`replication/`](replication/).
- **33-step arbitrary-target CPU (`N33-T`):** `z01`–`z04` were fixed deterministically in advance as `SHA-256("q8-n33t-ziel-20260929-i")[:16]` (pre-feed-forward working state). Three (`z01` 17.4 min / 11 cores, `z02` 3.2 min / 12 cores, `z03` 39.0 min / 12 cores) are verified in `preimages.json`; `z04` reached `2.82 × 10^9` `C18` trials (`0.66 × 2^32`) in 20 min on 12 cores without a hit. The portable ARM64 NEON + x86-64 SSE4.1 build (`solver/n33t/n33t_portable.c`) achieves `292,161 C18/s` on 1 thread (~4.08 core-hours mean) and `1,312,780 C18/s` on 8 threads (~54.5 min mean) on Apple M1 Max.
- **32–33 steps (`D1` GPU):** Solved once for the fixed random benchmark target `57c2f3a76010126e6e8a62ba38044d80` (digest of pre-feed-forward state `569fae40d764447e70ada721c2af1a70`). `solver/gpu/replay.sh` replays the exact hit batch on 1 CPU core (73 s for N32, 184 s for N33).

### 2. 1-Block & 2-Block Padded Full Hash (`padded_full_hash`, 55 B and 119 B, 29–31 steps)

Standard RFC 1321 IV and padding (`0x80 || 0…0 || 64-bit little-endian bit length`), every compression truncated to `N` steps with feed-forward after every block:

| Steps | Setting | Input Size | Targets Solved | Hardware & Cost |
|---:|---|---:|---|---|
| 29 | 1-block padded | 55 B | 3 / 3 random targets (`e1_n29`) | CPU, 47.7–53.4 s on 36 cores, 0 USD |
| **30** | 1-block padded (`solver/md5_1blk_padded_n30.c`) | 55 B | **5 / 5** random `SHA-256` targets (plus 1 prior `e1_n30` hit) | CPU (3T Apple M1 Max, NEON): `9.64–107.02 s` (**`28.92 s` median**, 0 USD) |
| 29 | 2-block padded | 119 B | 1 challenge + 3 / 3 random targets | CPU, < 1 min, 0 USD |
| 30 | 2-block padded | 119 B | 1 challenge + 6 / 6 random targets | CPU, 80.5–173.1 s on 36 cores / ~10 min on 14 threads, 0 USD |
| **31** | 2-block padded (`solver/md5_2blk_padded_n31.c`, Design `J`) | 119 B | **7 / 7** targets (1 challenge + **6 / 6** random `SHA-256` targets) | CPU (NEON, 0 USD): target #6 solved in `393.6 s` on 1T M1 Max (`block2 383.1 s` + `block1 5.4 s`); prior targets 1–5 in `30–1,425 s` on 8–16T |

`padded_preimages.json` contains **18 verified padded preimages**: 3 challenge 119-byte preimages (N29–N31), 6 additional 119-byte N31 replication targets (7 total for padded N31), 3 1-block 55-byte N29 preimages, and 6 1-block 55-byte N30 preimages (1 prior `e1_n30` + 5 arbitrary random `SHA-256` targets via `solver/md5_1blk_padded_n30.c`).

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

```bash
python3 verify.py                          # checks RFC 1321 + Zaikin + all 122 preimages (< 0.1 s)
python3 solve.py                           # finds a new 31-step preimage of 128 one-bits
python3 solve.py --steps 29 <32 hex>       # 29, 30 or 31 steps, any 128-bit target
python3 solve.py --seed 5 <32 hex>         # different seed, different preimage
solver/gpu/replay.sh 32                    # replay the 32-step GPU hit on 1 CPU core
solver/gpu/replay.sh 33                    # replay the 33-step GPU hit on 1 CPU core (~2 GB RAM)
```

For `N33-T` (`solver/n33t/`, portable ARM64 NEON + x86-64 SSE4.1 `n33t_portable.c` or x86-64 OpenMP `n33t_laeufer.c`), see [`solver/n33t/README.md`](solver/n33t/README.md).

## Files

| Path | Content |
|---|---|
| [`METHOD.md`](METHOD.md) | Algebraic constructions, `N33-T`, zero-residual, padded, `D1`, `F1`, and verification |
| [`verify.py`](verify.py) | Standalone zero-dependency verifier (RFC 1321 + Zaikin + all 121 preimages + negative controls) |
| [`preimages.json`](preimages.json) | 14 compression-function preimages (29–33 steps, including 3 `N33-T` random-target CPU hits) |
| [`padded_preimages.json`](padded_preimages.json) | 17 padded-hash preimages (2-block 119-byte N29–N31 + 1-block 55-byte N29–N30) |
| [`replication/`](replication/) | 90 verified compression preimages (30 random targets each for N29, N30, N31) |
| [`solve.py`](solve.py) | Compiles and runs `solver/z29.c`–`z31.c`, then verifies the result |
| [`solver/z29.c`](solver/z29.c), [`z30.c`](solver/z30.c), [`z31.c`](solver/z31.c), [`md5_1blk_padded_n30.c`](solver/md5_1blk_padded_n30.c) | CPU solvers for arbitrary targets (29–31 steps unpadded; 30 steps 55-byte 1-block padded) |
| [`solver/n33t/`](solver/n33t/) | Arbitrary-target 33-step CPU solver (portable `n33t_portable.c` for ARM64 NEON / x86-64 SSE4.1 + `n33t_laeufer.c`, `emit_c.c`, docs) |
| [`solver/gpu/`](solver/gpu/) | Fixed-target 32- and 33-step GPU solvers (`d1n32.cu`, `d1n33.cu`) and CPU `replay.sh` |
| [`research/`](research/) | Research prototypes, binding searches, noise tables, padded solvers, and prepared 34-step `F1` ([`research/README.md`](research/README.md)) |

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
