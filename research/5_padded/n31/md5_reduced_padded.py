"""Independent reduced MD5 with standard padding and feed-forward (for the external N31 challenge).

md5_steps(msg, steps): standard MD5 padding, standard IV, every compression truncated to the first
`steps` steps (0..steps-1), feed-forward (chaining value added) after each block; returns hex digest
in the usual MD5 byte order. With steps=64 it must equal hashlib.md5 (self-test).
No imports from the project.
"""
import hashlib
import struct
import sys

K = [int(abs(__import__("math").sin(i + 1)) * 2**32) & 0xFFFFFFFF for i in range(64)]
S = [7, 12, 17, 22] * 4 + [5, 9, 14, 20] * 4 + [4, 11, 16, 23] * 4 + [6, 10, 15, 21] * 4
M32 = 0xFFFFFFFF


def rotl(x, s):
    return ((x << s) | (x >> (32 - s))) & M32


def compress(cv, block, steps):
    a, b, c, d = cv
    m = struct.unpack("<16I", block)
    for i in range(steps):
        if i < 16:
            f, g = (b & c) | (~b & d), i
        elif i < 32:
            f, g = (d & b) | (~d & c), (5 * i + 1) % 16
        elif i < 48:
            f, g = b ^ c ^ d, (3 * i + 5) % 16
        else:
            f, g = c ^ (b | (~d & M32)), (7 * i) % 16
        a, d, c, b = d, c, b, (b + rotl((a + (f & M32) + K[i] + m[g]) & M32, S[i])) & M32
    return tuple((x + y) & M32 for x, y in zip(cv, (a, b, c, d)))


def pad(msg):
    ml = (8 * len(msg)) & 0xFFFFFFFFFFFFFFFF
    msg = msg + b"\x80"
    msg += b"\x00" * ((56 - len(msg) % 64) % 64)
    return msg + struct.pack("<Q", ml)


def md5_steps(msg, steps):
    cv = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
    p = pad(msg)
    for i in range(0, len(p), 64):
        cv = compress(cv, p[i:i + 64], steps)
    return struct.pack("<4I", *cv).hex()


if __name__ == "__main__":
    for t in (b"", b"abc", b"x" * 55, b"y" * 56, b"z" * 119, bytes(range(200))):
        assert md5_steps(t, 64) == hashlib.md5(t).hexdigest(), t
    if len(sys.argv) > 1:
        msg = bytes.fromhex(sys.argv[1])
        steps = int(sys.argv[2]) if len(sys.argv) > 2 else 31
        print(md5_steps(msg, steps))
    else:
        print("self-test ok (64 steps == hashlib.md5)")
