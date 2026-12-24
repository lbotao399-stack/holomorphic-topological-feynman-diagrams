"""Exhaustive q17 local-move scan, without refactoring the residual giant."""
from collections import Counter
from math import gcd
import k5_q7 as base
from k5_q15_geometry import enumeration,orbit,direct_kind
from k5_q17_rank_probe import original_rows,local_peel
from k5_q17_marked_local_probe import N,lower_candidates


def complete_first_moves():
    dom=sorted(enumeration(N));where={a:i for i,a in enumerate(dom)}
    fix={i for i,a in enumerate(dom) if direct_kind(a,N)}
    rows=sorted(set(original_rows(dom,where,fix)))
    active,_=local_peel(rows,len(dom),fix)
    assert sum(active)==52411
    source=lower_candidates(dom,active)
    assert len(source)==33071
    print("all relevant q15 sources",len(source),flush=True)
    narrow=set();counts=Counter()
    for k,a in enumerate(source,1):
        slots=[Counter() for _ in range(11)]
        for C in base.COTREES:
            ids=[j for j in (10,*C) if slots[j] is not None]
            if not ids:
                continue
            i=where[orbit(tuple(x+(j in C) for j,x in enumerate(a)))]
            if not active[i]:continue
            for j in ids:
                row=slots[j];row[i]+=1
                if len(row)>2: slots[j]=None
            if all(x is None for x in slots):break
        for row in slots:
            if row is None:counts["wide"]+=1
            elif not row:counts["zero"]+=1
            else:
                counts[len(row)]+=1
                g=gcd(*row.values())
                narrow.add(tuple(sorted((i,c//g) for i,c in row.items())))
        if k%5000==0:print("scanned",k,"narrow distinct",len(narrow),"all width classes",counts,flush=True)
    print("complete first-move width classes",counts,"narrow distinct",len(narrow),flush=True)
    projected={tuple((i,c) for i,c in row if active[i]) for row in rows}
    projected.discard(())
    now,wave=local_peel(sorted(projected|narrow),len(dom),{i for i,x in enumerate(active) if not x})
    print("additional exact orbit inclusions",sum(active)-sum(now),"remaining",sum(now),flush=True)
    if sum(now)==sum(active):
        print("NO_FIRST_LOCAL_MOVE_FROM_ANY_Q15_SHIFT_OR_POSITION_ROW",flush=True)
complete_first_moves()
