#!/usr/bin/env python3
"""Find a preimage of a 128-bit target under the 29-, 30- or 31-step MD5 compression function.

Usage:  python3 solve.py [--steps 29|30|31] [--seed S] [TARGET_HEX]
        (defaults: 31 steps, seed 1, target = 128 one-bits)

Compiles solver/z<steps>.c (needs gcc or cc), converts the target hash into the internal state
before feed-forward (state word = hash word - IV word mod 2^32), runs the solver on one core
until the first preimage, and checks the block with the independent code in verify.py.
For 32 steps (fixed target, GPU) see solver/gpu/; for 33 steps see solver/n33t/ (arbitrary targets on CPU) and solver/gpu/ (D1 on GPU).
"""
import argparse
import os
import struct
import subprocess
import sys
import time

from verify import IV, md5_compress

# solver arguments after "A B C D": seed, time limit (s), then the tuning values used in all published runs
TUNING = {29: ["1024", "262144"], 30: ["1024", "131072"], 31: ["256", "1048576", "6"]}

ap = argparse.ArgumentParser()
ap.add_argument("target", nargs="?", default="f" * 32)
ap.add_argument("--steps", type=int, default=31, choices=sorted(TUNING))
ap.add_argument("--seed", default="1")
ap.add_argument("--limit", default="300", help="time limit in seconds")
args = ap.parse_args()
target = args.target.lower()
assert len(target) == 32, "target must be 32 hex digits"

here = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(here, "solver", f"z{args.steps}")
if not os.path.exists(exe):
    cc = os.environ.get("CC", "gcc")
    subprocess.run([cc, "-O3", "-march=native", "-o", exe, exe + ".c"], check=True)

words = struct.unpack("<4I", bytes.fromhex(target))
state = [f"{(w - v) & 0xFFFFFFFF:08x}" for w, v in zip(words, IV)]
cmd = [exe, *state, args.seed, args.limit, *TUNING[args.steps]]
t0 = time.time()
out = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "FIRST": "1"}).stdout
wall = time.time() - t0
hits = [line for line in out.splitlines() if line.startswith("HIT")]
if not hits:
    sys.exit(f"no preimage within {args.limit} s (seed {args.seed}); try another seed")
block = hits[0].split("block=")[1].split()[0]
ok = md5_compress(bytes.fromhex(block), args.steps).hex() == target
print(f"steps   {args.steps}\ntarget  {target}\nblock   {block}\n"
      f"wall    {wall:.2f} s (one core, including table setup)\nverified by verify.py: {ok}")
sys.exit(0 if ok else 1)
