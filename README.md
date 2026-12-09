# Preimages for step-reduced MD5: 29 to 33 steps

**Preimages for the 31-step MD5 compression function in seconds on one core of a 2013
Xeon. 33 steps on rented GPUs.** The best previously published practical result is 29
steps: 4 days 17 hours on 192 cores (Zaikin, 2026). The solvers, the preimages found
and a standalone verifier are all in this repository:

```
python3 verify.py     # checks every preimage
python3 solve.py      # finds a new 31-step preimage of 128 one-bits
```

## How this was found: AI agents

I'm not a mathematician or a cryptanalyst. I saw a record and wanted to know how far
AI agents can go. So I directed them: the best OpenAI and Anthropic models of the time.
They developed the methods, wrote the solvers and found the preimages. They also wrote
this text.

The way there was interesting. At every new step count, the agents first explained why
it couldn't be done, and each time a new approach solved it anyway. 29 steps took weeks
of a whole agent swarm without a result. Then a newer model with a different idea
solved it in about 15 minutes.

**Don't trust it, verify it.** You don't have to take my word or the AI's word for
anything. `verify.py`, a short script in plain Python with no dependencies, checks every
preimage in a fraction of a second, and the solvers are here to reproduce the search.

## Results

All results are for the task of the current record (see "Task" below). Every block is
checked by `verify.py`.

| steps | targets solved | hardware | time |
|---|---|---|---|
| 29 | 128 one-bits (Zaikin's target), all zeros, more | 1 CPU core | 0.11–0.16 s, median 0.12 s (10 seeds, all-ones) |
| 30 | 128 one-bits, all zeros | 1 CPU core | 0.16–2.2 s, median 0.8 s (10 seeds, all-ones) |
| **31** | 128 one-bits, all zeros, 3 random targets | 1 CPU core | 1.6–12.4 s, median 7.7 s (10 seeds, all-ones) |
| 32 | one random target | 1 rented RTX 4090 | one hit after 38.6 min, about 0.56 USD |
| **33** | one random target | 4 rented RTX 4090 | one hit after 48 min, about 3.3 USD in total |

The CPU times were measured on 29 Nov 2026 on one core of an Intel Xeon E5-2697 v2, a CPU
from 2013. They are wall clock until the first preimage and include table setup.

To be honest about the 32- and 33-step results:

- Each was solved **once**, for one target. That target is not all-ones. It was drawn at
  random in advance (Python `random.Random(20260830)`, not filtered) and used as our
  benchmark: digest `57c2f3a76010126e6e8a62ba38044d80`.
- The GPU solvers have this target built in as four constants.
- The search is probabilistic. For 32 steps, the expected cost was about 1.8 GPU hours
  per hit (estimated beforehand), or roughly 4 days on one CPU core. The hit after 39 minutes
  was lucky. For 33 steps, the first round with a search
  space that was too small found nothing (1.52 USD). The second round found one hit after
  about 0.87 expected hits.
- You don't need a GPU to check that the search really found these blocks.
  `solver/gpu/replay.sh` re-runs, on one CPU core, exactly the GPU batch that contained the
  hit: 73 s for 32 steps and 184 s for 33 steps (measured 29 Nov 2026).

### Bonus: the whole hash with padding (29–31 steps)

`padded_preimages.json` contains 119-byte messages for real MD5 with standard padding,
where every compression is reduced to 29, 30 or 31 steps. The target
`0c8337a797343a5fa4766fb34dc89c81` was a challenge a friend gave me; I don't know how it
was generated. These messages were found in Sep 2026 on CPU, in under 1 to about 10 minutes on 14–16
threads. They are checked by `verify.py`, and the code that found them is in
`research/5_padded/`.

## How it works

The full explanation, with the construction for every step count, is in
[`METHOD.md`](METHOD.md). The core idea fits in four steps.

**1. Registers instead of message words.** Write `Q_i` for the register value after step
`i`. One MD5 step is

```
Q_i = Q_{i−1} + ROTL( Q_{i−4} + f(Q_{i−1}, Q_{i−2}, Q_{i−3}) + K_i + W_{g(i)} , s_i )
```

and it can be solved for the message word:

```
W_{g(i)} = ROTR(Q_i − Q_{i−1}, s_i) − Q_{i−4} − f(Q_{i−1}, Q_{i−2}, Q_{i−3}) − K_i
```

So the unknowns are the registers. The target fixes the last four, and any choice of
the others gives a message.

**2. Message reuse gives equations.** From step 16 on, MD5 uses the same 16 message
words again. Each reuse means: the word computed from the round-2 registers must equal
the word computed from the round-1 registers. For 31 steps that is 15 equations in 27
unknown registers.

**3. Register bindings switch off the nonlinearity.** MD5's functions F and G are
bitwise multiplexers. If you fix some registers to `0` or `~0`, or set two of them equal
(for example `Q12 = 0, Q13 = ~0, Q16 = Q15`), F and G turn into simple pass-throughs. With
the right set of bindings, the equations can be solved one after the other, exactly and
without search. Finding such sets was an automated search.

**4. Whatever stays coupled is solved modulo 2^32 − 1.** In that ring, rotation is an
exact multiplication, `ROTL(x, s) ≡ 2^s · x`, and a 32-bit addition differs from the
integer sum only by its carry. A coupled block becomes a linear congruence

```
λ · x + β + ν ≡ 0   (mod 2^32 − 1)
```

The carry noise `ν` takes only a few values. The solver tries the most frequent ones,
solves for `x`, and recomputes every candidate exactly.

How far this gets:

| steps | what remains after the bindings | cost per preimage |
|---|---|---|
| 29–31 | nothing: small linear blocks, plus at most two multiplexers handled by guessing | seconds on one core |
| 32 | one 32-bit check, plus a "soft binding" `Q7 = Q6` enforced through another equation | about 2^43.5 cheap steps (GPU) |
| 33 | the same as 32, because step 33 only fixes one more register per trial | similar (GPU) |

## Next: 34 steps

The 34-step search is prepared but was never run to a hit. Design F1 leaves a single
hard coupling, which is "absorbed" (assumed to take a simple form, then checked exactly).
A measurement run on one RTX 4090 gave an expected **10.4 GPU hours per hit**, about 4–6
USD of rented GPU time. Code, noise tables and the run command are in
[`research/4_n34/`](research/README.md#4_n34-the-next-step-34-steps-prepared-not-solved).
From 35 steps on, this approach runs out of bindings, and a new idea is needed.

## Timeline

- **22 Sep 2026:** first preimages for 29, 30 and 31 steps (an earlier, slower method:
  for 31 steps, 30 random targets in 338 s on 14 threads).
- **23 Sep 2026:** 32 steps on a rented GPU. Padded hash with 29, 30 and 31 steps on CPU.
- **24 Sep 2026:** 33 steps on four rented GPUs.
- **25 Sep 2026:** the fast CPU solvers in this repository (`solver/z29.c`, `z30.c`,
  `z31.c`).
- **After that, the results sat around for two months.** I didn't work on them further.
- **29 Nov 2026:** I re-checked everything under exactly the task definition of the
  current record and ran the CPU solvers on the record's target (128 one-bits). Then I
  published this repository.

## Check it yourself

```
python3 verify.py                          # checks every preimage in this repository
python3 solve.py                           # new 31-step preimage of 128 one-bits
python3 solve.py --steps 29 <32 hex>       # 29, 30 or 31 steps, any 128-bit target
python3 solve.py --seed 5 <32 hex>         # different seed, different preimage
solver/gpu/replay.sh 32                    # replay the 32-step GPU hit on one CPU core
solver/gpu/replay.sh 33                    # same for 33 steps (about 2 GB RAM)
```

You need Python 3 (standard library only). The solvers also need `gcc`, and the replays
need `g++`. The CUDA files in `solver/gpu/` build with `nvcc -O3 -arch=native`.

`verify.py` is independent of all solvers. Before it checks anything, it tests itself:
with all 64 steps it reproduces `hashlib.md5`, and with 29 steps it reproduces Zaikin's
published preimage of 128 one-bits. The second test shows that it computes exactly the
same function as the record paper. For every block, it also checks that one step more or
one step less does not hit the target.

## Task

The task is exactly the one in O. Zaikin's work (CP 2024, and the 2026 preprint
*Preimage attacks on round-reduced MD5, SHA-1, and SHA-256 using parameterized SAT
solver*, Sect. 8.3):

- one 512-bit message block, all bits free;
- standard MD5 initial value `67452301 efcdab89 98badcfe 10325476`;
- only the first N steps of the compression function (steps 0..N−1);
- the final feed-forward (adding the initial value) is kept, and there is no padding;
- the output must equal the given hash in all 128 bits.

## Context

| | MD5 steps | reported cost |
|---|---|---|
| Legendre, Dequen, Krajecki (SECRYPT 2012) | 28 | SAT solver |
| Zaikin (2026 preprint, Table 9) | 29 | 4 d 17 h on 192 cores |
| this repository | 31 | seconds on one CPU core |
| this repository | 33 | one hit for one target, about 3.3 USD on rented GPUs |

The methods are not SAT encodings. They are dedicated algebraic constructions on MD5's
step structure (see "How it works" and [`METHOD.md`](METHOD.md)).

This is published as is. The project is a few months old; when I looked, I couldn't find
anything comparable on this topic.

## Files

| file | content |
|---|---|
| `METHOD.md` | how the preimages were found: approaches, constructions, verification |
| `verify.py` | standalone verifier and reference implementation |
| `preimages.json` | compression-function preimages (29–33 steps) |
| `padded_preimages.json` | padded-hash preimages (29–31 steps) |
| `solve.py` | compiles and runs a CPU solver, then verifies the result |
| `solver/z29.c`, `z30.c`, `z31.c` | CPU solvers, any target |
| `solver/gpu/d1n32.cu`, `d1n33.cu` | GPU solvers for 32 and 33 steps, fixed target |
| `solver/gpu/replay.sh` | CPU replay of the GPU batch that found each hit |
| `research/` | all research code in development order: binding searches, prototypes, noise tables, the padded solvers, and the prepared 34-step search ([`research/README.md`](research/README.md)) |

All solver files are unchanged since Sep 2026. Their SHA-256 hashes:

```
574b9148502f110aa60d0d06c2f682fa1b0060d6ffe8dd0cb6948becf9bfa3a1  solver/z29.c   (2026-09-25)
cd0b4511f44bcb4ae95041f89d6d08cf0d724af5560e629aac722d29c25cba01  solver/z30.c   (2026-09-25)
8593a86e3ac7b66521a5398495d63978436d706396a0215cbcf7678fa19703f7  solver/z31.c   (2026-09-25)
c7dc4eaa0bd41a5e148100599a3ffcf5ccdd2588ba174d7090082323f4664033  solver/gpu/d1n32.cu   (2026-09-23)
8772601ad248ebca3461151a22c656ff30096a02ac6ca0fba6f09bc793dc7387  solver/gpu/d1n33.cu   (2026-09-24)
```

## Citation

If you use this work, please cite it as:

```bibtex
@misc{ioannidis2026md5,
  title={Preimages for Step-Reduced {MD5}: 29 to 33 Steps},
  author={Ioannidis, Nikolaos},
  year={2026},
  publisher={GitHub},
  howpublished={\url{https://github.com/aimbit-ni/md5-step-reduced-preimages}},
}
```

## License

MIT, see `LICENSE`.
