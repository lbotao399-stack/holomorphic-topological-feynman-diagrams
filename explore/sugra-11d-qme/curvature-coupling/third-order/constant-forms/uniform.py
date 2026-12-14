"""Extremal weight and alternating degree checks for simultaneous lifts."""
from collections import Counter
from itertools import combinations
from math import comb
import json
from flint import fmpz_mat


def minimum(n):
    ans = 0
    d = 1
    while n:
        a = min(n,d+1)
        ans += a*d
        n -= a
        d += 1
    return ans


def exterior(q):
    """Rank of the simultaneous raising and lowering map on weight zero."""
    powers = list(combinations(range(5),q))
    columns = [v for v in powers if sum(v) == 2*q]
    target = [v for v in powers if abs(sum(v)-2*q) == 1]
    data = fmpz_mat(len(target),len(columns))
    for j,v in enumerate(columns):
        for i,b in enumerate(v):
            for move in (-1,1):
                k = b+move
                if k in range(5) and k not in v:
                    w = v[:i]+(k,)+v[i+1:]
                    data[target.index(w),j] += b if move < 0 else 4-b
    mult = len(columns)-data.rank()
    count = Counter(sum(p)-2*q for p in powers)
    assert len(powers) == comb(5,q) and mult == count[0]-count[1]
    return dict(degree=q, weight_zero=len(columns),rank=data.rank(),invariants=mult)


def sample(d):
    """Top alternating polynomial on an integral balanced family."""
    exponents = [(j,i-j) for i in range(1,d+1) for j in range(i+1)]
    n = len(exponents)
    points = [(x,x**(d+1)) for x in range(1,n)]
    points.append(tuple(-sum(a) for a in zip(*points)))
    det = int(fmpz_mat([[x**a*y**b for a,b in exponents] for x,y in points]).det())
    assert all(sum(a)==0 for a in zip(*points)) and det
    return dict(n=n,degree=minimum(n),last=points[-1],determinant=str(det))


def main():
    ext = [exterior(q) for q in range(6)]
    assert [q["invariants"] for q in ext] == [1,0,0,0,0,1]
    checks = Counter()
    candidates = []
    for N in range(7,23):
        for D in range(2,65):
            for s in range(65):
                n = N+s
                for i in range(D+1,D+6):
                    a,r = divmod(3*(i-1-D),2)
                    if r or i < a+s:
                        continue
                    if i > a+s:
                        assert 2*(n-7)+i+1+D > 0
                        checks["positive_fiber"] += 1
                        continue
                    d = (4*(n-2+i)+5*(1-i+D))//2
                    assert d == 4*n-2*N-4+a//3
                    if d < minimum(n):
                        checks["alternating"] += 1
                    else:
                        assert a==6 and N==7 and 9<=n<=14 and d==minimum(n)
                        if ext[n-9]["invariants"]:
                            candidates.append([N,D,s,n,d])
                        else:
                            checks["exterior"] += 1
                assert 2*(n-8)>-4*D and 2*N+s-19 > -5*D
                assert 3*N+2*s-14 > -5*D
                if s >= 2*D-3:
                    i0 = max(1,n+s-12,s+4-2*D)
                    rmax = s+3-2*D
                    assert n-6+i0-1-2*rmax > -D
                    checks["axis"] += 1
    assert candidates==[[7,3,2,9,20],[7,8,7,14,40]]
    return dict(checks=checks,exterior=ext,candidates=candidates,
                alternants=[sample(d) for d in (3,4)])


if __name__ == "__main__":
    print(json.dumps(main(),indent=2))
