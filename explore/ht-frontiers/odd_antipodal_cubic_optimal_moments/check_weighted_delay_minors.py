from fractions import Fraction as Q
def det(matrix):
    a = [[Q(v) for v in row] for row in matrix]
    out=Q(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]), None)
        if j is None: return Q(0)
        if j!=i: a[i],a[j]=a[j],a[i];out=-out
        pivot=a[i][i];out*=pivot
        for j in range(i+1,len(a)):
            v=a[j][i]/pivot
            a[j]=[x-v*y for x,y in zip(a[j],a[i])]
    return out
def check(r,k):
    m=k-r-2
    s=[a*a for a in range(1,r+1)]
    h=[1]+[0]*(m+r)
    for v in [s[0]]+s:
        for j in range(1,len(h)):
            h[j]+=v*h[j-1]
    H=lambda n,l: h[n-l] if l<=n else 0
    V=lambda l,v: v**l
    def derivative(n,v):return sum(H(n,l)*V(l,v) for l in range(n+1))
    assert det([[derivative(n,v) for v in s] for n in range(m,m+r)])>0
    assert det([[derivative(n,v) for v in [0]+s] for n in range(m,m+r+1)])>0
    exps=[0]+list(range(m+1,m+r+1))
    assert det([[H(n,l) for l in exps] for n in range(m,m+r+1)])==h[m]>0
    assert det([[V(l,v) for v in [0]+s] for l in exps])>0
    for n in range(m,m+r+1):
        assert derivative(n,0)==h[n]
for r in range(1,7):
    for k in (2*r+2, 2*r+4): check(r,k)
print("PASS weighted exact u and augmented minors for twelve independent size checks")
