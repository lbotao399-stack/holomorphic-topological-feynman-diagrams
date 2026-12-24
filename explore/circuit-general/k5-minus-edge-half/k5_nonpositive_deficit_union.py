#!/usr/bin/env python3
"""Coordinatewise census of the analytic q17 direct domain against old peel."""
from k5_q15_geometry import enumeration, direct_kind, INC
from k5_q17_matching_probe import original_rows,local_peel,residual_rows
n=17
D=sorted(enumeration(n));where={a:i for i,a in enumerate(D)}
old={i for i,a in enumerate(D) if direct_kind(a,n)}
positive=tuple(all(sum(a[e] for e in group)>n for group in INC) for a in D)
assert sum(positive)==52411 and len(D)-sum(positive)==154985
assert all(not positive[i] for i in old)
rows=sorted(set(original_rows(D,where,old)))
active,_=local_peel(rows,len(D),old)
assert tuple(map(bool,active))==positive
print("positive all-five deficit orbits",sum(positive),"nonpositive",len(D)-sum(positive))
print("coordinatewise equality with old unresolved",sum(active))
