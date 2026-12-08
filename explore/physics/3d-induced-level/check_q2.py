"""{Q_0, Q2hat} = 0 on every gauge-neutral monomial at weight Jw (exact, Fractions), using the
integer-letter operators of ilevel.py.  Usage: python3 check_q2.py THEORY JW [KERNEL_ORDER]"""
import sys, time
import ilevel as IL

th, gw = IL.make(sys.argv[1]); Jw = int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 4
A = IL.Alg(th, Jw, gw); ops = IL.Ops(A, IL.load_K(M))
secs = IL.enumerate_sectors(A)
t0 = time.time(); n = bad = nz = 0
def lin(op, P):
    out = {}
    for m, c in P.items():
        for u, d in op(m).items():
            v = out.get(u, 0) + c * d
            if v: out[u] = v
            else: out.pop(u, None)
    return out
for k, b in sorted(secs.items()):
    for m in b:
        q2 = ops.q2(m)
        left = lin(ops.q0, q2); right = lin(ops.q2, ops.q0(m))
        for u, c in right.items():
            v = left.get(u, 0) + c
            if v: left[u] = v
            else: left.pop(u, None)
        n += 1; bad += bool(left); nz += bool(q2)
print(th.name, "Jw", Jw, "monomials", n, "Q2hat != 0 on", nz, "anticommutator failures", bad, "t=%.0fs" % (time.time() - t0))
