"""Turn a j31 HIT line (block 2 + chaining value) into a full 119-byte message for padded N31.
Usage: python3 finish_hit.py <j31_out_file> <hit_index> <e278_binary> <seed> <outdir>
Steps: parse CV (A,B,C,D) and block-2 words; block-1 target state = CV - IV; run the E278 unpadded-N31 solver
(outer iterations 0,1,2,... until a HIT); write block1/block2/message hex files. Verification is done
separately in a fresh process (verify_full.py)."""
import struct, subprocess, sys, os
M = 0xFFFFFFFF
IV = (0x67452301, 0xEFCDAB89, 0x98BADCFE, 0x10325476)
out_file, idx, e278, seed, outdir = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
hits = [l for l in open(out_file) if l.startswith('HIT')]
h = hits[idx]
tok = h.split()
cv = tuple(int(x, 16) for x in h.split('CV(A,B,C,D)=')[1].split()[:4])
W = [int(x, 16) for x in h.split(' W=')[1].split()[:16]]
b2 = struct.pack('<16I', *W)
assert b2[55] == 0x80 and W[14] == 952 and W[15] == 0, 'padding fields'
t1 = tuple((c - i) & M for c, i in zip(cv, IV))
print('CV (A,B,C,D):', ' '.join('%08x' % x for x in cv))
print('block-1 target state (A,B,C,D) = CV - IV:', ' '.join('%08x' % x for x in t1), flush=True)
os.makedirs(outdir, exist_ok=True)
b1 = None
for o in range(0, 64):
    args = [e278, '31', '%08x' % t1[0], '%08x' % t1[1], '%08x' % t1[2], '%08x' % t1[3], seed, str(o), str(o + 1), '16', '32', '32']
    r = subprocess.run(args, capture_output=True, text=True)
    with open(os.path.join(outdir, 'block1_e278.log'), 'a') as fh:
        fh.write('# ' + ' '.join(args) + '\n' + r.stdout + r.stderr)
    hl = [l for l in r.stdout.splitlines() if l.startswith('HIT')]
    print('outer', o, 'hits', len(hl), flush=True)
    if hl:
        b1 = bytes.fromhex(hl[0].split('block=')[1].strip())
        break
assert b1 is not None, 'no block 1 within 64 outer iterations'
msg = b1 + b2[:55]
open(os.path.join(outdir, 'block1_hex.txt'), 'w').write(b1.hex() + '\n')
open(os.path.join(outdir, 'block2_hex.txt'), 'w').write(b2.hex() + '\n')
open(os.path.join(outdir, 'message_hex.txt'), 'w').write(msg.hex() + '\n')
print('block1', b1.hex()); print('block2', b2.hex()); print('message (%d bytes)' % len(msg), msg.hex())
