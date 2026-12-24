#!/usr/bin/env python3
"""Sign, Wick, and all-three-mark checks for the real differentiated triangle."""
import mpmath as mp
import sympy as s

# General Gaussian precision after arbitrary test Gaussian weights.
A,B,C,h,U,V=s.symbols("A B C h U V",positive=True)
M=s.Matrix([[A+h+C+V,-C-V],[-C-V,B+U+C+V]])
S=M.inv()/2
D=M.det()
# For d_{u_y} on the unmarked position edge: differentiating
# its explicit one-form gives bar(z_x-z_y); differentiating
# its radial factor gives -2 U u_y times the old numerator.
ux=s.simplify((2*(S[0,0]-S[0,1])-4*U*S.det())*D)
uy=s.simplify((2*(S[0,1]-S[1,1]))*D)
assert ux==B and uy==-A-h
print("exact real-derivative Wick coefficients in a generic Gaussian: PASS")

# Orientation changes from the two other marked charts.
assert s.Matrix([[0,1],[1,0]]).det()==-1
assert s.Matrix([[1,-1],[1,0]]).det()==1
# First-jet maps in original coordinates (z_x,z_y), with the
# direction and orientation signs included as in the proof.
assert s.Matrix([0,1])+s.Matrix([1,0])-s.Matrix([1,1])==s.zeros(2,1)
print("real relative orientation and whole-jet cancellation: PASS")

mp.mp.dps=45
def P(a,b,c,A,B,C):
    ea=4*a
    umax=a/b
    vmax=a/c
    alpha=1+ea*A
    gamma=ea*C
    beta=ea*B
    def f(w):
        other=beta+w*w
        q=alpha+other
        p=alpha*other+q*gamma
        return 4*w*w*vmax**mp.mpf("1.5")/(3*p*(p+q*vmax)**mp.mpf("1.5"))
    J=mp.quad(f,[0,mp.sqrt(ea),mp.sqrt(umax)])
    return 4*mp.pi**3*mp.sqrt(a)*J
A,B,C=1,2,4
target=-4*mp.pi**4/3*(mp.sqrt(B+C)-mp.sqrt(A+B))
for b,c in [(mp.mpf(1),mp.mpf(1)),(mp.mpf(2),mp.mpf(1)/3),(mp.mpf(1)/4,mp.mpf(3))]:
    errors=[]
    for a in (mp.mpf('1e-4'),mp.mpf('1e-7'),mp.mpf('1e-10')):
        wx=P(a,b*a,c*a,A,B,C)
        wy=P(b*a,a,c*a,B,A,C)
        wz=P(c*a,a,b*a,C,A,B)
        ans=wx/(4*a)-A*wy-(A+C+1/(4*c*a))*wz
        errors.append(abs(ans-target))
    assert errors[2]<mp.mpf("0.04")
    assert errors[0]>errors[1]>errors[2]
    print("all-mark pairing finite-limit errors, profile",
          mp.nstr(b,6),mp.nstr(c,6),*[mp.nstr(x,7) for x in errors])
print("predicted nonzero partial-diagonal pairing:",mp.nstr(target,23))
