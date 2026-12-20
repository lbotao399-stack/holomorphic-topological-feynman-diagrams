from itertools import combinations
from fractions import Fraction as Q
for k in (1,2,3):
    n=4+4*k
    E=list(combinations(range(4),2))
    E +=[(a,4+j) for j in range(k) for a in (0,1)]
    for j in range(k):
        E+=list(combinations((4+j,4+k+3*j,5+k+3*j,6+k+3*j),2))
    marks={4+k+3*j for j in range(k)}
    if k==1:marks.add(0)
    others=[i for i in range(n) if i not in marks]
    count=0
    for mask in range(1<<len(others)):
        S=marks|{j for i,j in enumerate(others) if mask>>i&1}
        F=[(a,b) for a,b in E if a in S and b in S]
        if len(F)<2*len(S)-2:continue
        conn={min(S)}
        for _ in S:
            for a,b in F:
                if a in conn or b in conn:conn.update((a,b))
        if conn==S:
            assert S==set(range(n)) and len(F)==2*n-2
            count+=1
    assert count==1
assert Q(1,2)**10*Q(5,10**8)>Q(2,10**12)
print("Exact marker-only induced-subset test (k=1,2,3), broad-profile finite-width margin verified.")
