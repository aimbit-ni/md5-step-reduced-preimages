#!/usr/bin/env python3
"""Verify preimages of step-reduced MD5 (29 to 33 steps, compression and padded).

Task (same as Zaikin, CP 2024 and the 2026 preprint): one 512-bit message block, standard
MD5 IV, only the first N steps of the compression function, the final feed-forward
(adding the IV) is kept, no padding (or standard Merkle-Damgard padding for padded_preimages.json).
The output must equal the full 128-bit target.

Python 3 standard library only. Run:  python3 verify.py
"""
import argparse
import glob
import hashlib
import json
import math
import os
import struct
import sys

IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
K = [int(abs(math.sin(i + 1)) * 2**32) & 0xFFFFFFFF for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4 + [4, 11, 16, 23] * 4 + [6, 10, 15, 21] * 4
MASK = 0xFFFFFFFF

RFC1321_VECTORS = [
    (b"", "d41d8cd98f00b204e9800998ecf8427e"),
    (b"a", "0cc175b9c0f1b6a831c399e269772661"),
    (b"abc", "900150983cd24fb0d6963f7d28e17f72"),
    (b"message digest", "f96b697d7cb7938d525a2f31aaf161d0"),
    (b"abcdefghijklmnopqrstuvwxyz", "c3fcd3d76192e4007dfb496cca67e13b"),
    (b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d174ab98d277d9f5a5611c2c9f419d9f"),
    (b"1234567890" * 8, "57edf4a22be3c955ac49da2e2107b67a"),
]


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


def flip_bit0(data: bytes) -> bytes:
    return bytes([data[0] ^ 1]) + data[1:]


def verify_compress_entry(e: dict) -> bool:
    block = bytes.fromhex(e["block_hex"])
    assert len(block) == 64
    steps = e["steps"]
    target = e["target_hex"]
    out = md5_compress(block, steps).hex()
    hit = out == target
    ctrl_steps = any(md5_compress(block, n).hex() == target for n in (steps - 1, steps + 1))
    ctrl_flip = md5_compress(flip_bit0(block), steps).hex() == target
    return hit and not ctrl_steps and not ctrl_flip


def verify_padded_entry(e: dict) -> bool:
    msg = bytes.fromhex(e["message_hex"])
    steps = e["steps"]
    target = e["target_hex"]
    out = md5_padded(msg, steps).hex()
    hit = out == target
    ctrl_steps = any(md5_padded(msg, n).hex() == target for n in (steps - 1, steps + 1))
    ctrl_flip = md5_padded(flip_bit0(msg), steps).hex() == target
    return hit and not ctrl_steps and not ctrl_flip


def self_test():
    # RFC 1321 vectors and multi-block messages against hashlib.md5 at full 64 steps.
    for msg, expected in RFC1321_VECTORS:
        assert md5_padded(msg, 64).hex() == expected
        assert hashlib.md5(msg).hexdigest() == expected
        if len(msg) <= 55:
            block = msg + b"\x80" + b"\x00" * (55 - len(msg)) + struct.pack("<Q", 8 * len(msg))
            assert md5_compress(block, 64).hex() == expected
    for msg in (b"The quick brown fox jumps over the lazy dog", b"x" * 119, bytes(range(200))):
        assert md5_padded(msg, 64) == hashlib.md5(msg).digest()
    # Zaikin's published 29-step preimage of 128 one-bits (Table 4 of the 2026 preprint).
    words = [0xCA1ED26C, 0x53005D49, 0xECA03C53, 0xA3D7BA2E, 0xE6068FEA, 0x60367546,
             0xDDA0DC31, 0x2F8A23EC, 0x9201CDB9, 0x6E805F20, 0xDE276453, 0xD40C08E8,
             0x4691E663, 0x63F8A4CC, 0x8F2807FB, 0x0FA40D5D]
    zaikin_block = struct.pack("<16I", *words)
    assert md5_compress(zaikin_block, 29) == b"\xff" * 16
    assert md5_compress(zaikin_block, 28) != b"\xff" * 16
    assert md5_compress(zaikin_block, 30) != b"\xff" * 16
    assert md5_compress(flip_bit0(zaikin_block), 29) != b"\xff" * 16
    print("self-test ok: RFC 1321 (64 steps) = hashlib.md5; Zaikin's 29-step all-ones preimage + N+/-1/1-bit controls ok")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--block", help="check a single 64-byte block (128 hex digits)")
    ap.add_argument("--steps", type=int, help="number of steps for --block")
    ap.add_argument("--target", help="expected 128-bit output for --block (default: from preimages.json)")
    args = ap.parse_args()

    self_test()
    with open(os.path.join(here, "preimages.json")) as fh:
        entries = json.load(fh)
    if args.block is not None:
        target = args.target or next(e["target_hex"] for e in entries if e["steps"] == args.steps)
        out = md5_compress(bytes.fromhex(args.block), args.steps).hex()
        print(f"steps={args.steps}  target={target}  output={out}  {'OK' if out == target else 'FAIL'}")
        raise SystemExit(0 if out == target else 1)

    ok = 0
    for e in entries:
        passed = verify_compress_entry(e)
        ok += passed
        out = md5_compress(bytes.fromhex(e["block_hex"]), e["steps"]).hex()
        print(f"steps={e['steps']}  target={e['target_hex']}  output={out}  {'OK' if passed else 'FAIL'}")
    print(f"{ok}/{len(entries)} compression-function preimages verified")

    with open(os.path.join(here, "padded_preimages.json")) as fh:
        padded = json.load(fh)
    pok = 0
    for e in padded:
        passed = verify_padded_entry(e)
        pok += passed
        msg = bytes.fromhex(e["message_hex"])
        out = md5_padded(msg, e["steps"]).hex()
        print(f"padded  steps={e['steps']}  len={len(msg):3d} bytes  target={e['target_hex']}  output={out}  "
              f"{'OK' if passed else 'FAIL'}")
    print(f"{pok}/{len(padded)} padded-hash preimages verified")

    rep_files = sorted(glob.glob(os.path.join(here, "replication", "*.json")))
    rok = 0
    rtot = 0
    for path in rep_files:
        with open(path) as fh:
            rows = json.load(fh)
        file_ok = sum(1 for r in rows if verify_compress_entry(r))
        rok += file_ok
        rtot += len(rows)
        print(f"replication  {os.path.relpath(path, here)}  {file_ok}/{len(rows)} verified  "
              f"{'OK' if file_ok == len(rows) else 'FAIL'}")
    print(f"{rok}/{rtot} replication compression-function preimages verified")

    total_ok = ok + pok + rok
    total = len(entries) + len(padded) + rtot
    raise SystemExit(0 if total_ok == total else 1)


if __name__ == "__main__":
    main()
