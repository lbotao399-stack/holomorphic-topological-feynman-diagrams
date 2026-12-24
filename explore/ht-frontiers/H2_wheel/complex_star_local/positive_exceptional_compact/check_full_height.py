import sys,pickle
from collections import Counter
r=pickle.load(open(sys.argv[1],'rb'))
def exp2(row,g):
    i,j,k,l,m,n,p,q,a,b=row
    h=min(g,1)
    return 4*(i+j)+2*g*k+2*(2+g)*p+2*h*q+min(2*(a+b),9)+2*(4+g)-11*(2+g+h)
for g,m,n in [(0,6,79),(1,7,42),(2,6,60)]:
    hist=Counter(exp2(row,g) for row in r)
    assert min(hist)==m and hist[m]==n
assert min(i+j+k+2*p for i,j,k,l,m,n,p,q,a,b in r)==9
assert [min(sum(row[:3])-row[w]+row[6] for row in r) for w in range(3)]==[5,5,5]
print("PASS: full-height shell minimum exponents (3,7/2,3), their counts, and all bright margins")