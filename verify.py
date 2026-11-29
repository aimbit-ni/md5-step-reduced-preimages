#!/usr/bin/env python3
"""Verify preimages of the step-reduced MD5 compression function (29 to 33 steps).

Task (same as Zaikin, CP 2024 and the 2026 preprint): one 512-bit message block, standard
MD5 IV, only the first N steps of the compression function, the final feed-forward
(adding the IV) is kept, no padding. The output must equal the full 128-bit target.

Python 3 standard library only. Run:  python3 verify.py
"""
import hashlib
import json
import math
import struct

IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
K = [int(abs(math.sin(i + 1)) * 2**32) & 0xFFFFFFFF for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4 + [4, 11, 16, 23] * 4 + [6, 10, 15, 21] * 4
MASK = 0xFFFFFFFF


def rotl(x, c):
    return ((x << c) | (x >> (32 - c))) & MASK


def md5_compress(block: bytes, steps: int, cv=IV) -> bytes:
    """MD5 compression function reduced to its first `steps` steps, with feed-forward."""
    m = struct.unpack("<16I", block)
    a, b, c, d = cv
    for i in range(steps):
        if i < 16:
            f, g = (b & c) | (~b & d), i
        elif i < 32:
            f, g = (d & b) | (~d & c), (5 * i + 1) % 16
        elif i < 48:
            f, g = b ^ c ^ d, (3 * i + 5) % 16
        else:
            f, g = c ^ (b | ~d), (7 * i) % 16
        f &= MASK
        a, d, c, b = d, c, b, (b + rotl((a + f + K[i] + m[g]) & MASK, S[i])) & MASK
    return struct.pack("<4I", *((x + y) & MASK for x, y in zip((a, b, c, d), cv)))


def md5_padded(msg: bytes, steps: int) -> bytes:
    """Whole MD5 hash (standard padding, standard IV, Merkle-Damgard chaining),
    every compression reduced to its first `steps` steps."""
    data = msg + b"\x80" + b"\x00" * ((55 - len(msg)) % 64) + struct.pack("<Q", 8 * len(msg))
    cv = IV
    for i in range(0, len(data), 64):
        cv = struct.unpack("<4I", md5_compress(data[i:i + 64], steps, cv))
    return struct.pack("<4I", *cv)


def self_test():
    # Full 64 steps on a correctly padded block must reproduce hashlib's MD5.
    for msg in (b"", b"abc", b"The quick brown fox jumps over the lazy dog"):
        block = msg + b"\x80" + b"\x00" * (55 - len(msg)) + struct.pack("<Q", 8 * len(msg))
        assert md5_compress(block, 64) == hashlib.md5(msg).digest()
    for msg in (b"x" * 119, bytes(range(200))):
        assert md5_padded(msg, 64) == hashlib.md5(msg).digest()
    # Zaikin's published 29-step preimage of 128 one-bits (Table 4 of the 2026 preprint).
    words = [0xCA1ED26C, 0x53005D49, 0xECA03C53, 0xA3D7BA2E, 0xE6068FEA, 0x60367546,
             0xDDA0DC31, 0x2F8A23EC, 0x9201CDB9, 0x6E805F20, 0xDE276453, 0xD40C08E8,
             0x4691E663, 0x63F8A4CC, 0x8F2807FB, 0x0FA40D5D]
    assert md5_compress(struct.pack("<16I", *words), 29) == b"\xff" * 16
    print("self-test ok: 64 steps = hashlib.md5; Zaikin's 29-step all-ones preimage reproduced")


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--block", help="check a single 64-byte block (128 hex digits)")
    ap.add_argument("--steps", type=int, help="number of steps for --block")
    ap.add_argument("--target", help="expected 128-bit output for --block (default: from preimages.json)")
    args = ap.parse_args()
    self_test()
    with open("preimages.json") as fh:
        entries = json.load(fh)
    if args.block:
        target = args.target or next(e["target_hex"] for e in entries if e["steps"] == args.steps)
        out = md5_compress(bytes.fromhex(args.block), args.steps).hex()
        print(f"steps={args.steps}  target={target}  output={out}  {'OK' if out == target else 'FAIL'}")
        raise SystemExit(0 if out == target else 1)
    ok = 0
    for e in entries:
        block = bytes.fromhex(e["block_hex"])
        assert len(block) == 64
        out = md5_compress(block, e["steps"]).hex()
        hit = out == e["target_hex"]
        # control: the same block must not hit with one step less or more
        ctrl = any(md5_compress(block, n).hex() == e["target_hex"] for n in (e["steps"] - 1, e["steps"] + 1))
        ok += hit and not ctrl
        print(f"steps={e['steps']}  target={e['target_hex']}  output={out}  {'OK' if hit and not ctrl else 'FAIL'}")
    print(f"{ok}/{len(entries)} compression-function preimages verified")
    with open("padded_preimages.json") as fh:
        padded = json.load(fh)
    pok = 0
    for e in padded:
        msg = bytes.fromhex(e["message_hex"])
        out = md5_padded(msg, e["steps"]).hex()
        hit = out == e["target_hex"]
        ctrl = any(md5_padded(msg, n).hex() == e["target_hex"] for n in (e["steps"] - 1, e["steps"] + 1))
        pok += hit and not ctrl
        print(f"padded  steps={e['steps']}  len={len(msg)} bytes  target={e['target_hex']}  output={out}  "
              f"{'OK' if hit and not ctrl else 'FAIL'}")
    print(f"{pok}/{len(padded)} padded-hash preimages verified")
    ok += pok
    entries = entries + padded
    raise SystemExit(0 if ok == len(entries) else 1)


if __name__ == "__main__":
    main()
