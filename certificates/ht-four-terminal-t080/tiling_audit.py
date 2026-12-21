from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
old={(Q('1.04'),Q('1.045')),(Q('1.075'),Q('1.08'))}
expected=set()
for first,pitch,count in [('1.04','.005',12),('1.10','.01',10)]:
    first,pitch=Q(first),Q(pitch)
    for i in range(count): expected.add((first+i*pitch,first+(i+1)*pitch))
assert len(expected)==22
p=Q('1.04')
for a,b in sorted(expected):
    assert p==a<b
    p=b
assert p==Q('1.20')
cover={}
skip=set()
for row in L:
    if row.startswith('certified finite slab '):
        _,_,_,a,b,l,h,*_=row.split()
        cover.setdefault((Q(a),Q(b)),[]).append((Q(l),Q(h)))
    if row.startswith('skipping independently certified .08 stress tile '):
        a,b=map(Q,row.split()[-2:])
        assert (a,b) not in skip
        skip.add((a,b))
assert skip==old and set(cover)==expected-old
for bcell,intervals in sorted(cover.items()):
    p=Q('0.04')
    for a,b in sorted(intervals):
        assert p==a<b
        assert b-a in [Q('.04'),Q('.02'),Q('.01')]
        assert ((a-Q('.04'))/(b-a)).denominator==1
        p=b
    assert p==Q('.08')
assert L.count('all twenty remaining added .08 finite density tiles pass')==1
assert L[-1]=='EXIT 0'
M=[re.fullmatch(r'worker_exit=0 peak_RSS_KiB=(\d+) seconds=(\d+\.\d+) hard_AS_bytes=805306368',row) for row in L]
M=[m for m in M if m]
assert len(M)==1 and int(M[0][1])<=768*1024 and Q(M[0][2])<=470
print(f'Exact nonoverlap and coverage: old stress {len(skip)}, new {len(cover)} b-cells; {sum(map(len, cover.values()))} certified dyadic t leaves; union [26/25,6/5] x [1/25,2/25].')
print(f'Child wall {M[0][2]}s, peak RSS {M[0][1]} KiB.')
