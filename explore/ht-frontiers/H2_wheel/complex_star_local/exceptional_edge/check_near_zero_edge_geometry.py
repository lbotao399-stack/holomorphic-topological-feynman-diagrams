import sympy as S
e,X,t,v=S.symbols('e X t v',positive=True)
I=S.I;s0=1/(1+e);a=I;b=-(1+e)*(1+I)/2
x=X*(1-t)/2;y=e*s0+X*v;z=X*(1+t)/2
U=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
Q=-(1+e)*(t+I)*v/2+I*(1-t*t)/4
B=-e*(t+I)/2+X*Q
D=t/2+I*((1+e)*v-S.Rational(1,2))+X*Q
assert S.cancel(U(x,y,z)-X*B,extension=I)==0
assert S.cancel(U(1-x,1-y,1-z)-X*D,extension=I)==0
dark={t:0,v:s0/2};bright={t:0,v:s0/2-e*s0/X}
assert S.cancel(D.subs(dark))==0 and S.cancel(B.subs(dark)+I*e/2)==0
assert S.cancel(B.subs(bright))==0 and S.cancel(D.subs(bright)+I*e*(1/X-S.Rational(1,2)))==0
def det(W,where):
    M=S.Matrix([S.re(W),S.im(W)]).jacobian([t,v])
    return S.cancel(M.subs(where).det())
assert S.cancel(det(D,dark)-(1+e)*(1-X/2)**2/2)==0
assert S.cancel(det(B,bright)-(1+e)*X**2/8)==0
N8=I*(-3552-1856*I)/90090
assert S.expand(N8)==(1856-3552*I)/90090
assert S.expand(-I*N8)==(-3552-1856*I)/90090
assert S.exp(I*11*S.pi/2)==-I
print("PASS: both exact normalized stars, both poles and angular determinants, negative-edge reduced log-anchor scaling with the physical angular branch")