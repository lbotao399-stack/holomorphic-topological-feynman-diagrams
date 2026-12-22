"""Finite exceptional partitions for fixed-length puncture shifts -1,0,1."""
from collections import Counter
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "planar-bracket"))
from quotient import possible
sys.path.insert(0, str(root.parent / "third-order" / "uniqueness" / "weight25"))
from stabilizer import planar


def exceptional():
    entries = Counter()
    for delta in range(6, 9):
        for s in (-1, 0, 1):
            for n in range(9):
                for j in range(3):
                    d = delta - 1 - s - n - j
                    if d < 0:
                        continue
                    for u in range(3*d//2 + 1):
                        a = 3*d - 2*u
                        if a > 6:
                            continue
                        # T=7 gives the smallest weight.
                        r = 14 + d - u - j
                        assert r > 1
                        if j or n < 2:
                            continue
                        if n == 2:
                            assert u + min(a, 6-a) < r+4
                            continue
                        if a == 6 and not u:
                            assert d == 2 and n == delta-3-s
                        for drop in (0, 1):
                            for partition in possible(d, u, a, drop):
                                t = sum(partition)+drop-1-s-d
                                if t >= 7 and t % 2:
                                    entries[(delta, s, n, t, u, 6-a, partition)] += 1
    assert entries == Counter({(8, -1, 3, 7, 6, 3, (6, 4, 2)): 1})
    print("exception (delta,s,n,T,u,sheaf,partition)", *entries)


def dimensions():
    for k in range(5, 17):
        r = 4*k-4
        dims = [planar(n,r)[0]-planar(n,r)[2] for n in range(3, 8)]
        assert dims[0] == 1
        target5 = dims[2]-dims[1]+1
        target6 = dims[3]-target5
        assert 0 <= target5 <= dims[3] and 0 <= target6 <= dims[4]
        print("k", k, "planar dims", *dims, "needed ranks", target5, target6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    exceptional()
    dimensions()

def fifth_order():
    from stabilizer import full, precise
    # delta = length - T, s is the shift in the punctured complex.
    # Keys are planar length, positive weight, shear count, normal count, sheaf degree.
    def terms(delta, s):
        out = {}
        for n in range(11):
            for j in range(3):
                d = delta-1-s-n-j
                for u in range(3*d//2+1):
                    a, c = 3*d-2*u, 7+delta-n-u
                    if a > 6 or c < 0:
                        continue
                    r = 14+d-u-j
                    assert r > 1
                    if j or n < 2:
                        continue
                    if n == 2:
                        assert r+4 > u+min(a, 6-a)
                        continue
                    q = planar(n, r)
                    count = sum(v*(q[h]-q[h+2]) for h,v in precise(u,c,a).items())
                    if count:
                        out[n,r,u,c,6-a] = count
        return out
    for delta in (8,9):
        for s in (-2,-1,0):
            print(7+delta,s,sorted(terms(delta,s).items()))
    assert terms(8,-1) == {(3,13,6,6,3):2,(6,16,0,9,0):48}
    assert terms(9,-1) == {(3,13,7,6,2):2,(4,13,6,6,3):13,(7,16,0,9,0):54}
    for delta in (8,9):
        assert all(x[-1]==0 for x in terms(delta,0))
        assert all(x[-1] == 0 or x[-1]>=5 for x in terms(delta,-2))
    assert [full(u,c,6-h)[9] for u,c,h in
            ((6,6,3),(6,5,3),(5,6,4),(7,6,2),(7,5,2))] == [1,0,0,0,0]
    assert planar(3,13)[9]-planar(3,13)[11]==2
    assert [planar(n,16)[0]-planar(n,16)[2] for n in range(6,10)] == [24,27,9,0]
    print("fifth trace scalar", (6+3)//3, "planar multiplicity", 2)


if __name__ == "__main__":
    fifth_order()
