import sympy as S
import mpmath as mp
A,u,x,s,q=S.symbols("A u x s q", real=True)
X=S.symbols("X",positive=True)
for sig in (-1,1):
    za=A-x; zd=x-sig*u
    va=za/S.sqrt(X*s); vd=zd/S.sqrt(X*(1-s))
    E=va*va+vd*vd
    jac=S.det(S.Matrix([va,vd]).jacobian([x,s]))
    assert S.simplify(jac*4*S.sqrt(s)*S.sqrt(1-s)+S.diff(E,x))==0
    center=(1-s)*A+s*sig*u
    assert S.factor(E-(A-sig*u)**2/X-(x-center)**2/(X*s*(1-s)))==0
raw=sum(S.exp(-(A-sig*u)**2/X)*S.sin(q*((1-s)*A+s*sig*u)) for sig in [-1,1])
desired=2*S.exp(-u*u/X)*((1-s)*q*S.cos(q*s*u)+2*u/X*S.sin(q*s*u))
assert S.simplify(S.diff(raw,A).subs(A,0)-desired)==0
assert S.simplify(S.limit(desired/q,q,0)-2*S.exp(-u*u/X)*(1-s+2*s*u*u/X))==0
b,a,D_b,D_a=S.symbols("b a D_b D_a",positive=True)
F_b,F_a=u*D_b/b,u*D_a/a
Fpa=(1-2*u*u/a)*D_a/a
wedge=S.det(S.Matrix([[-1,b/a],[2*F_b*F_a,D_b*Fpa]]))
assert S.factor(wedge+D_b*D_a/a)==0
mp.mp.dps=30
def activate(qv,Xv,uv):
    return mp.sqrt(mp.pi*Xv)/2*mp.exp(-uv*uv/Xv)*mp.quad(
        lambda s: mp.exp(-qv*qv*Xv*s*(1-s)/4)*((1-s)*mp.cos(qv*s*uv)+(2*uv/Xv)*mp.sin(qv*s*uv)/qv),[0,1])
for Xv in (.2,1,5,20):
    for uv in (1,1.5,2):
        qv=mp.mpf("1e-6")
        closed=mp.sqrt(mp.pi*Xv)/2*mp.exp(-uv*uv/Xv)*(mp.mpf(".5")+uv*uv/Xv)
        assert abs(activate(qv,Xv,uv)/closed-1)<mp.mpf("1e-10")
print("Exact split Jacobian, Gaussian spectator derivative, and normal jump cancellation passed.")
print("Twelve positive small-frequency spectator limits independently replayed.")

powers=(S.Rational(3,2),S.Rational(3,2),S.Rational(1,2),S.Rational(1,2))
mass=S.prod(S.gamma(z) for z in powers)/S.gamma(sum(powers))
mean=powers[2]/sum(powers)
moment=S.sqrt(S.pi)*mass*(S.Rational(1,2)+mean)/(6*u)
assert S.simplify(moment-5*S.pi**S.Rational(5,2)/(1152*u))==0
print("Exact reduced spectator angular moment: 5*pi^(5/2)/(1152*u).")
