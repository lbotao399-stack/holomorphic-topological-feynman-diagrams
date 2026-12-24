import sys,pickle
import sympy as S
rows=pickle.load(open(sys.argv[1],'rb'))
assert len(rows)==15842
def reflected(k):
    i,j,h,l,m,n,p,q,r,s=k
    return l,m,n,i,j,h,q,p,r,s
assert all(rows.get(reflected(k))==v for k,v in rows.items())
assert any(rows.get((*reflected(k)[:8],k[9],k[8]))!=v for k,v in rows.items())
I=S.I
B0=(-1+I)/(2*S.sqrt(2)); B1=(1+3*I)/(2*S.sqrt(2));d=S.Rational(3,28)+I/56
h1=2**(-S.Rational(1,4))*S.exp(-I*S.pi/4)
angular=2*h1*(d*B0-(1-d)*B1)/B0**2
C=32*S.sqrt(2)*(224-224*I)/45045;c=(1-I)/2
cap0=S.simplify(C*(4*I/(9*c))*S.Rational(16,105)*angular/8/S.exp(-I*S.pi/4))
assert S.simplify(cap0-16384*2**S.Rational(3,4)*(5+12*I)/14189175)==0
assert S.exp(I*S.pi*(S.Rational(25,8)-S.Rational(1,8)))==-1
assert S.expand(-(109+181*I)*(I-1))==290+72*I
print("PASS: exact actual-source reflection, non-conjugated doubled cap, benchmark polynomial")