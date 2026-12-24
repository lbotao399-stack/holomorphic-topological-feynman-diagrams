"""Orderly K5 integer-index enumeration by color-set stabilizers."""
from fractions import Fraction as F
import k5_q7 as base

MASK = 1023
BIT = tuple(1 << (9-i) for i in range(10))
RULES=base.rules(base.K5)
# Stable enough to precompute all actions on edge subsets for S5.
ACTION=[]
for perm in base.AUTOS:
    images=[0]*1024
    for m in range(1,1024):
        bit = m & -m
        j=10-bit.bit_length()
        images[m]=images[m^bit]|BIT[perm[j]]
    ACTION.append(images)


def representatives(q):
    q=F(q)
    cap=(q.numerator-1)//q.denominator
    total=int(6*q)

    def rec(mask,r,w,grp,parts):
        if r==cap:
            if w!=r*mask.bit_count():
                return
            all_parts=parts+(mask,)
            alpha=tuple(next(j for j,m in enumerate(all_parts,1) if m&bit) for bit in BIT)
            if base.conv(alpha,q,RULES):
                yield base.orbit(alpha),120//len(grp)
            return
        use=mask
        while True:
            left=(mask^use).bit_count()
            nxt=w-r*use.bit_count()
            if (r+1)*left <= nxt <= cap*left:
                stabilizer=[]
                for g in grp:
                    m=ACTION[g][use]
                    if m>use:
                        break
                    if m==use:
                        stabilizer.append(g)
                else:
                    yield from rec(mask^use,r+1,nxt,tuple(stabilizer),parts+(use,))
            if not use:
                break
            use=(use-1)&mask

    yield from rec(MASK,1,total,tuple(range(120)),())


if __name__=="__main__":
    for q in (F(5,2),F(7,2),F(9,2),F(11,2),F(13,2)):
        data=dict(representatives(q))
        assert all(base.orbit(a)==a for a in data)
        print(q,len(data),sum(data.values()),flush=True)
