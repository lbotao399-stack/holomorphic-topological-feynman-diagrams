import sympy as S
e=S.symbols('e', positive=True)
x,y,z=S.symbols('x y z', real=True)
i=S.I; q=S.sqrt(2)*e; den=1-q+e**2
for side in (0,1):
    b=(-1-i)/2+(1 if side==0 else i)*e/S.sqrt(2)
    T=i+b+i*b
    U=lambda X,Y,Z:i*b*X*Y+i*X*Z+b*Y*Z
    V=lambda X,Y,Z:U(1-X,1-Y,1-Z)
    point=(q,e**2/den,0) if side==0 else (0,e**2/den,q)
    assert S.simplify(V(*point))==0
    assert S.simplify(U(*point)-(i*b if side==0 else b)*q*e**2/den)==0
    args=(q+e**2*x,e**2*y,e**2*z) if side==0 else (e**2*x,e**2*y,q+e**2*z)
    p,r=[S.Poly(S.expand(f(*args)),e) for f in (U,V)]
    B=S.sqrt(2)*((1-i)*y/2+i*z if side==0 else i*x-(1+i)*y/2)
    D=-(1+i)*x/2+i*y+(1-i)*z/2-i
    assert all(p.nth(j)==0 for j in range(3)) and all(r.nth(j)==0 for j in range(2))
    assert S.expand(p.nth(3)-B)==S.expand(r.nth(2)-D)==0
    L=S.re(B)-S.im(B) if side==0 else -S.re(B)-S.im(B)
    M=S.im(D)-S.re(D) if side==0 else S.im(D)+S.re(D)
    assert S.expand(L/S.sqrt(2)-M)==1
print('PASS: both exact face entries, both leading second-scale stars, both separation identities')