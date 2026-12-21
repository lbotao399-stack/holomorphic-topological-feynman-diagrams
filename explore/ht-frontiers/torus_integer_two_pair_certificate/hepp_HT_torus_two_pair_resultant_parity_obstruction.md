# Unbounded parity exclusions for two fully nonresonant shortest pairs

Consider an original fixed-source reciprocal shortest tie with independent vectors k=(x,y), l=(X,Y), |t|<1/2. Both pairs have nonzero distinct absolute source labels. At least one of x,X is odd by unimodularity; swap the ordered pairs if necessary to make x odd and orient l to give determinant δ=+1. This may reverse the sign of t but preserves whether the open seam is protected. Then (Y=(1+Xy)/x) is its actual integer value.

The exact proof below excludes any simultaneous S₂,S₃ zero at a physical t in the following residue classes, without a size bound:
- X even and either y even, or not all of (X≡0pmod4), (y≡xpmod4), (y−x+X≡4pmod8) hold. Only 1/16 of the residues with x odd and X even are left by this test (proportion refers to residue classes, not an asserted geometric density).
- X odd and (X²\not\equiv x²pmod {16}).

The result is exact for all sizes, not a search over bounded integer basis coordinates. It excludes many further cases inside the geometric narrow-shear residual strip.

## Reduced quartic resultant and endpoint multiplicity

Use the generic cleared signed second and third polynomials F,G and the exact identity of the preceding geometric-shear note. Set
```
C=x²+X²−2txX, W=xy+XY−t(xY+Xy), h=1−t²,
R=9(x⁴+X⁴) C (8W+5C)+8 x⁴X⁴ h².
```
Then G−15x²X²hF=−8δR, so F,G and F,R have precisely the same common roots. Form (F_0=xF), (R_0=xR) after determinant substitution; these are polynomials in x,X,y,t. The exact resultant factors with a compact residual polynomial H:
```
Res_t(F₀,R₀) = −20736 X⁸x⁴(x−X)²(x+X)² L_+ L_- H,
L_+ = x[5(x−X)+8(y−Y)],
L_- = x[5(x+X)+8(y+Y)] .
```
The replay builds H by exact polynomial quotient, so it does not rely on trusting a printed 675-term expansion. It has total degree 35 and degree 9 in y. Cases x²=X² are separately impossible by the geometric strip; assume x²≠X² below. The leading t-coefficient of F₀ cannot vanish: up to fixed nonzero factors it is ((x+y)(x+2y)−(X+Y)(X+2Y)). If it vanished, write u=x+y,v=x+2y,U=X+Y,V=X+2Y. Then uv=UV and uV−Uv=1. Thus the product of consecutive integers uV and Uv is the square (uv)². Both coprime factors would have to be squares in absolute value; consecutive such nonzero integers do not exist. So at least one of u,v must vanish, a forbidden resonance (a-label zero or opposite labels). R₀ has exact degree four since xX≠0.

If H≠0 and neither L_+ nor L_- vanishes, coprimality follows immediately. If one L vanishes, the only obvious endpoint of the gcd is t=+1 for L_+ or t=−1 for L_-; both L factors cannot vanish because (5x+8y,5X+8Y)=0 would contradict determinant one. At fixed x,X each L is linear in y with nonzero slope 8(x∓X), and its vanishing is simple. Thus the resultant has order exactly one as a polynomial of y near the given value, since H and all other prefactors are nonzero. The Sylvester matrix nullity equals degree of the gcd (the degrees of the two polynomials at that y do not drop); a matrix analytic in one scalar parameter with nullity r has determinant vanishing order at least r by multilinearity, or invertible row/column reduction at that parameter. Hence the common root t=±1 uses the entire gcd, with no physical interior root. This handles endpoint resultant factors rigorously rather than treating resultant zero as a physical cancellation.

## Exact coefficient contents by parity

For x=a+4u, X=b+4v, y=d+4w, the replay expands H and removes the exact common power of 2 in every coefficient, then checks the resulting polynomial over F₂. When X is even, for any even y the normalized quotient is 1 already with no power removed. When y is odd, every mod-4 class except b=0 and d=a has normalized quotient 1 after division by 2⁴ or 2⁵. In the exceptional mod-4 classes, H/2⁸ reduces to (1+u⁴+v⁴+w⁴). For integer inputs this is odd unless (y−x+X≡4pmod8). When X is odd, H/2¹⁰ reduces to (u+v+boldsymbol{1}_{a\ne b}), equal to ((X²−x²)/8 mod 2) for odd x and X. Each residue proof therefore applies to every integer lift, and the stated classes have H nonzero.

No assertion is made for the remaining residue classes unless independently excluded by another theorem. The physical conclusion here is that leading and next signed coefficients cannot both vanish, so the shortest action must survive on the open two-pair seam in every certified class.

## Exact symbolic replay

```python
import sympy as s
x,X,y,Y,t,A,B,dx,dy,m=s.symbols('x X y Y t A B dx dy m')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(P,A,B,dx,dy,m).terms()
def calc(n,j,N,J):
 h=1-t*t; a=N-t*n;b=J-t*j;d=n-j
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 G=0
 for (i,k,q,_,e),c in terms:
  r=2-(i+k-(1-q))//2
  G+=c*a**i*b**k*d**e*j**(5-i-k-e)*h**r*(a if q else -n)
 return F,G
f,g=calc(x+y,y,X+Y,Y)
F,G=calc(X+Y,Y,x+y,y)
pf=s.Poly(s.expand(-X**2*f+x*x*F),t)
pg=s.Poly(s.expand(-X**4*g+x**4*G),t)

Y0=(1+X*y)/x
h=1-t*t; C=x*x+X*X-2*t*x*X; W=x*y+X*Y-t*(x*Y+X*y)
Rprime=9*(x**4+X**4)*C*(8*W+5*C)+8*x**4*X**4*h*h
FF=s.cancel(x*pf.as_expr().subs(Y,Y0))
RR=s.cancel(x*Rprime.subs(Y,Y0))
print('starting quartic resultant',flush=True)
res=s.resultant(FF,RR,t)
Lplus=s.cancel(x*(5*(x-X)+8*(y-Y0)))
Lminus=s.cancel(x*(5*(x+X)+8*(y+Y0)))
D=s.Poly(-20736*X**8*x**4*(x-X)**2*(x+X)**2*Lplus*Lminus,x,X,y)
H=s.Poly(res,x,X,y).exquo(D)
assert H.total_degree()==35 and len(H.terms())==675 and H.degree(y)==9
print('quartic resultant exact quotient verified',flush=True)
from math import comb
def shift(p,i,a,d):
 result={}
 for k,c in p.items():
  for j in range(k[i]+1):
   e=k[:i]+(j,)+k[i+1:]
   result[e]=result.get(e,0)+c*comb(k[i],j)*a**(k[i]-j)*d**j
 return {q:v for q,v in result.items() if v}
def cls(AA,DS):
 P={k:int(c) for k,c in H.terms()}
 for i in range(3):P=shift(P,i,AA[i],DS[i])
 b=min((abs(c)&-abs(c)).bit_length()-1 for c in P.values())
 Q=s.Add(*(x**a*X**d*y**e for (a,d,e),c in P.items() if c>>b&1))
 z={}
 for aa in range(2):
  for dd in range(2):
   for ee in range(2):
    z[(aa,dd,ee)]=int(Q.subs({x:aa,X:dd,y:ee}))%2
 return b,Q,z


for aa in [1,3]:
 for dd in [0,2]:
  for ee in [0,1,2,3]:
   b,Q,_=cls((aa,dd,ee),(4,4,4))
   if ee%2==0: assert (b,Q)==(0,s.Integer(1))
   elif dd==0 and aa==ee: assert (b,Q)==(8,1+x**4+X**4+y**4)
   elif dd==2 and aa!=ee: assert (b,Q)==(5,s.Integer(1))
   else: assert (b,Q)==(4,s.Integer(1))
for aa in [1,3]:
 for dd in [1,3]:
  for ee in [0,1,2,3]:
   b,Q,_=cls((aa,dd,ee),(4,4,4))
   assert (b,Q)==(10,x+X+int(aa!=dd))
print('all residue polynomial contents verified')
```

## Refined odd/odd closure and an actual 2-adic limitation

If x,X are odd and (X²≡x²pmod{16}), substitute x=a+8u, X=b+8v, y=d+8w for a,b∈{1,3,5,7}, d∈{0,…,7}. The exact content is 2¹¹ and the quotient reduces to (u+v+1+(b²−a²)/16) modulo 2. This equals (1+(X²−x²)/16 mod 2). Consequently **all** fully nonresonant odd/odd seams are protected by this parity proof except possibly (v_2(X²−x²)=4). This includes the earlier cases (X²\not\equiv x² mod 16), and adds all equal-square cases modulo 32. To replay, append to the shared code:
```python
for aa in [1,3,5,7]:
    for dd in [1,3,5,7]:
        if (aa*aa-dd*dd)%16: continue
        for ee in range(8):
            b,Q,_=cls((aa,dd,ee),(8,8,8))
            assert b==11 and Q==x+X+(1+(dd*dd-aa*aa)//16)%2
```
These checks passed. There is also a genuine limitation to pursuing arbitrary higher powers of two alone. At the mod-4 odd/odd substitution, the polynomial after dividing by 2¹⁰ reduces to (u+v+boldsymbol{1}_{a\ne b}). Thus its derivative in u is a unit on the sole candidate residue, and for each fixed lifted v,w, Hensel's lemma produces a unique 2-adic solution u of H=0 in that class. These are only 2-adic resultant zeros and need not be associated to ordinary integers or a real physical cosine. They show that no finite purely two-adic residue-Divisibility test on H can exclude all the remaining local classes.
