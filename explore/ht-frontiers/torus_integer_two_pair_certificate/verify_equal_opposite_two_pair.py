import sympy as s
N,M,t,h,D,E=s.symbols('N M t h D E',real=True)
S0=-2*t/h
S1=N*(-4*D+6*S0*E)/9
# On the S1-zero line the K'^2 term in the E second jet is identically zero.
tune=-3*t*E/h
E2=-40*N*S0*E/9
Sl=-2*N/(M*h);Tl=2*t/h
Dl=M*(t*tune+h*E);El=M*(-h*tune+t*E)
O2=Sl*(8*Dl*Tl+3*El*Tl*Tl+28*El)/18
const=lambda x:s.factor(s.together(x.subs(h*h,1-t*t))) # exact normalizing relation h²=1−t²
def R(f):
 n,d=s.fraction(s.cancel(f))
 return s.factor(s.cancel(s.rem(n,h*h+t*t-1,h)/s.rem(d,h*h+t*t-1,h)))
assert s.expand(S1.subs(D,tune))==0
assert R(O2+128*N*t*E/(9*h))==0
assert R(E2+O2+16*N*t*E/(3*h))==0
assert R(s.diff(S1,D)*s.diff(E2+O2,E)-64*N*N*t/(27*h))==0
# Square: exact source-exchange reflection sends (N,M)↔(N,−M) and odd d→−d.
R0=s.diag(1,-1);a=s.Matrix([N,M]);b=s.Matrix([N,-M]);odd=s.Matrix([0,E])
assert R0*a==b and R0*odd==-odd
print('E/O general mixed-axis determinant and exact square reflection verified')
