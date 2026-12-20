import itertools
import sympy as S
import mpmath as mp

a,b,d,A,u,x,ha,hd,hs=S.symbols("a b d A u x ha hd hs", positive=True)
for sigma in (-1,1):
    za,zd=A-x,x-sigma*u
    # Rows in dx, da, dd column order. First wedge H with the two real heat forms.
    mat=S.Matrix([[0,ha,hd],[-1,-za/(2*a),0],[1,0,-zd/(2*d)]])
    expected=(ha*zd/d-hd*za/a)/2
    assert S.expand(mat.det()+expected)==0  # moving dx to the front changes this common sign
    pair=S.expand(2*a*d*expected)
    assert S.expand(pair-(x*(a*ha+d*hd)-sigma*u*a*ha-A*d*hd))==0
    assert S.factor((pair-(x*b*hs-sigma*u*a*ha-A*d*hd)).subs(hd,(b*hs-a*ha)/d))==0

for k in range(2,7):
    # Ordered hol minors, common b row 0, each pair labelled 1+2i,2+2i.
    hs0=S.Rational(3,7)
    rows=[]
    for i in range(k):
        row=[-hs0]+[0]*(2*k)
        row[2*i+1],row[2*i+2]=S.Rational(i+2,i+3),-S.Rational(i+4,i+5)
        rows.append(row)
    W=S.Matrix(rows)
    for i,j in itertools.permutations(range(k),2):
        base=[0]+[2*l+1 for l in range(k) if l!=j]
        alternate=[(2*i+2 if c==2*i+1 else c) for c in base]
        assert W[:,base].det()/W[i,2*i+1]==W[:,alternate].det()/W[i,2*i+2]
        # Omitting dx_j in the Ward spatial pattern is mandatory for this base.
        covered={l for l in range(k) if (2*l+1 in base or 2*l+2 in base)}
        assert set(range(k))-covered=={j}

mp.mp.dps=40
for Xi,Xj in itertools.product(map(mp.mpf,("0.00001","0.3","1","12","8000")),repeat=2):
    # b=z^2 removes the integrable origin singularity.
    den=lambda z: Xi*Xj+z*z*(Xi+Xj)
    z0=mp.sqrt(Xi)
    unweighted=mp.pi/mp.sqrt(Xi*Xj*(Xi+Xj))
    weighted=mp.quad(lambda z: 2*z*z/(Xi*den(z)),[0,z0])+mp.quad(lambda z: 2/den(z),[z0,mp.inf])
    assert weighted<=unweighted and weighted<=4/((Xi+Xj)*z0)
    theta=mp.mpf(".3")
    assert weighted<=4*Xi**(-1-theta/2)*Xj**(-mp.mpf(".5")+theta/2)
print("Complementary slot signs and b-minor ratios verified exactly.")
print("All 25 b-denominator and exponent transfer controls passed.")
