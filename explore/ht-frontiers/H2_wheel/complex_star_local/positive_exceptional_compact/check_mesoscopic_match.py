import sys,pickle
import sympy as S
I=S.I;d=S.Rational(3,28)+I/56
M=S.sqrt(2)/3; B1=(1+3*I)/(2*S.sqrt(2)); W=(1-2*d)/3; W1=(1+d)/2
R=B1/M
J=[W,W1+S.Rational(3,2)*R*W,S.Rational(3,2)*R*W1+S.Rational(15,8)*R**2*W]
F=[S.expand(j*S.beta(k+1,S.Rational(7,2)-k).rewrite(S.gamma)) for k,j in enumerate(J)]
H=[S.expand(F[k]/9+(2*F[k-1]/3 if k else 0)+(F[k-2] if k>1 else 0)) for k in range(3)]
assert H==[S.Rational(11,1323)-I/2646,(1079+157*I)/17640,S.Rational(1369,11760)+92*I/735]
rows=pickle.load(open(sys.argv[1],'rb'))
mins={}
for i,j,k,l,m,n,p,q,r,s in rows:
    d=2*(2*i+2*j+k+3*p+2*q)+min(2*(r+s),9)-43
    mins[q]=min(d,mins.get(q,999))
assert mins==dict(enumerate((0,4,2,6,10,13,15,17,19)))
assert min(S.Rational(mins[q],2)-q+S.Rational(9,2) for q in range(5,9))==6
print("PASS: all intermediate counterterms and exact mesoscopic source valuations")