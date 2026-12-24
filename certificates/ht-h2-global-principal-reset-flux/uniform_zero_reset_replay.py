from fractions import Fraction as F
import sys
h=F(1,10);w=F(1,200)
# Ratio perturbations from complex cut shifts plus target source color changes.
assert 2*h/(1-h)+(3+h)*w/(1-h)<F(1,4)
assert F(3,2)*h/(1-h)+4*w/(1-h)<F(1,4)
assert (F(1,2)+h)/(1-h/2)<1
rows=[list(map(int,l.split())) for l in open(sys.argv[1])]
assert len(rows)==718 and sum(abs(r[-1]) for r in rows)==14544
for i,j,k,l,m,n,p,q,r,s,c in rows:
 assert r==s==0 and p+q==8 and i+j+k+l+m+n==12
 assert i+j+k+2*p+q==l+m+n+2*q+p==18
 assert min(i+j+p,j+k+p,l+m+q,m+n+q)>=5
M=12**20*14544
assert F(10,9)**2*F(4,3)**11*M*(5*2**6+5*2**8+2**16)<10**35
assert 13+8*h*10**35<10**36
center=F(9506936726019,10**12)
assert F(50,49)**11*(center+F(734,1000))<13
L=F(3,40);rho=2
assert L*(rho+F(1,rho))/2<h
K=160; eta=F(2*10**36,2**K)
assert 1-(F(1,1000)/L)**2>F(99,100)**2
B=(K*(13+eta)+(K+2)*eta)/(8*L*F(99,100))
assert B<3600
w0=F(1,1000);target=F(2,10**8);R=F(3,1000)
assert w0+target+R<F(1,200)
assert F(30408941962,10**12)-3600*target/R>F(64,10000)
print("PASS: uniform signed label through zero, complex target radius 2e-8, normalized real lower >.0064")
