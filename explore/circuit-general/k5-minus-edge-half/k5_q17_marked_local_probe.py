
"""Fallback local q17 certificates from q15 shifts; does not factor the giant.

Run only if further local membership beyond the position peel is useful.
"""
from collections import Counter
from itertools import islice
from math import gcd
import sys

import k5_q7 as base
from k5_q15_geometry import enumeration,orbit,converges,direct_kind
from k5_q17_rank_probe import original_rows,local_peel

N=17
MASKS=tuple((C,sum(1<<i for i in C)) for C in base.COTREES)


def lower_candidates(dom,active):
    lower=set()
    for a,live in zip(dom,active):
        if not live:continue
        req=sum(1<<i for i,x in enumerate(a) if x==8)
        forbid=sum(1<<i for i,x in enumerate(a) if x==1)
        for C,mask in MASKS:
            if (mask&req)!=req or mask&forbid:
                continue
            b=tuple(x-(i in C) for i,x in enumerate(a))
            if converges(b,N-2):
                lower.add(orbit(b))
    return sorted(lower)


def shift_rows(lo,where,active):
    for a in lo:
        terms=[]
        for C in base.COTREES:
            b=orbit(tuple(x+(i in C) for i,x in enumerate(a)))
            i=where[b];assert converges(b,N)
            if active[i]:terms.append((C,i))
        for mark in (None,*range(10)):
            row=Counter(i for C,i in terms if mark is None or mark in C)
            if row:
                zz=tuple(sorted(row.items()))
                g=gcd(*row.values())
                yield tuple((i,x//g) for i,x in zz)


def main(budget):
    dom=sorted(enumeration(N))
    where={a:i for i,a in enumerate(dom)}
    fix={i for i,a in enumerate(dom) if direct_kind(a,N)}
    rows=sorted(set(original_rows(dom,where,fix)))
    active,_=local_peel(rows,len(dom),fix)
    assert sum(active)==52411
    # Everything marked inactive by the position peel is already known in the
    # two-channel quotient. Do not retain any such columns in the next pool.
    source=lower_candidates(dom,active)
    selected=source if budget<0 else source[:budget]
    print("lower sources touching the unresolved quotient",len(source),
          "sources actually scanned",len(selected),flush=True)
    border=set(shift_rows(selected,where,active))
    position={tuple((i,c) for i,c in row if active[i]) for row in rows}
    position.discard(())
    print("projected lower shift rows",len(border),
          "initial singleton and pair rows",sum(len(r)==1 for r in border),sum(len(r)==2 for r in border),flush=True)
    rows2=sorted(position|border)
    now,waves=local_peel(rows2,len(dom),{i for i,x in enumerate(active) if not x})
    isolated={i for i in range(len(dom)) if active[i] and not now[i]}
    sat=sum(dom[i].count(8)==5 for i in isolated)
    print("new exact two-channel orbit inclusions",len(isolated),"saturated among them",sat,
          "remaining",sum(now),flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]) if len(sys.argv)>1 else 8000)
