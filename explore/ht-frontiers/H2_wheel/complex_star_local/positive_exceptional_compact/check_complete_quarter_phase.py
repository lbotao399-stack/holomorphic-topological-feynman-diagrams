import pickle,sys
import sympy as S
rows=pickle.load(open(sys.argv[1],'rb'))
assert len(rows)==15842
def reflect(k):
    i,j,h,l,m,n,p,q,r,s=k
    return l,m,n,i,j,h,q,p,r,s
assert all(rows.get(reflect(k))==v for k,v in rows.items())
assert min(sum(k[:3])-k[v]+k[6] for k in rows for v in range(3))==5
I=S.I; pi=S.pi; th=pi/4
E=S.exp(2*I*th)
assert E==I and S.exp(-2*I*th)==-I
assert S.expand((1+I)*(1-E))==2
assert S.exp(-5*I*th/2-3*I*pi/8)==-1
assert S.expand(-(109+181*I)*(S.exp(-2*I*th)-1))==-72+290*I
beta=lambda x,y:S.simplify(S.beta(x,y).rewrite(S.gamma))
assert beta(S.Rational(9,2),S.Rational(9,2))==35*pi/32768
assert S.simplify(beta(S.Rational(9,2),S.Rational(9,2))+S.Rational(4,105)*beta(S.Rational(7,2),S.Rational(7,2)))==863*pi/688128
assert S.sin(th)==S.sqrt(2)/2
print("PASS: fixed quarter-phase pole/finite benchmark, exact reflection, bright pair margins and tangent cut distance")