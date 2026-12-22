# Genus-zero arithmetic reduction of the anchor contact

This note concerns the previously normalized one-edge angular log contact in the prescribed vertical slit, at A=1,E=1/2. The two channels are the exact rational and Euler-master coefficient polynomials from the anchor packet. No value or transcendence inference is made here.

Write s=2q-1, introduce t=s+sqrt(1+s²)>0, and put e=sgn(X), where X=-s/2. Use e=+1 for t in [sqrt(2)-1,1], and e=-1 for t in [1,sqrt(2)+1]. Then
```
s=(t-t^(-1))/2,
b=(t+t^(-1))/(2 sqrt(2)),
U_1=(t-i)²/(8t),
W_e=Q_e(t)/(4t),
Q_e(t)=a_e t²-2it+b_e,
a_e=-1+e 3/sqrt(2), b_e=1+e 3/sqrt(2).
```
Indeed, 1+i s=i(t-i)²/(2t), and the residue value W_e is -s/2+e(3/2)b-i/2. The discriminant of Q_e is -18 because a_e b_e=7/2. Thus both roots are distinct, nonzero, and not equal to i (Q_e(i)=4).

On each indicated real interval W_e lies strictly in the lower complex half-plane. Use its principal square root there, which agrees with the previously stipulated vertical branch at the contour evaluation points. Use sqrt(U_1)=(t-i)/sqrt(8t), with positive square root of the real t. For y_e²=Q_e(t) choose the continuous algebraic lift y_e=2 sqrt(t) sqrt(W_e), choosing its initial point by the same branch. Hence
```
sqrt(U_1) sqrt(W_e)=(t-i) y_e/(sqrt(32) t).
```
The t intervals never cross a zero of either star and all endpoint lifts are algebraic. The formula does not replace a transported logarithm by an arbitrary endpoint principal logarithm.

For each packet monomial f s^n W^k in the numerator F, the one-dimensional integrand (including dq=ds/2) is
```
[-e pi f/(2 C (k-13/2))]
  s^n U_1^(-7) W_e^(k-6)
  [sqrt(U_1) sqrt(W_e)]^(-1)  ds,
C=3/2.
```
Thus after separating pi the form is rational on the conic y_e²=Q_e(t), with coefficients algebraic; the apparent quartic radical has a square factor. A reproducible rationalization is to choose a root r_1 of Q_e and let m=y_e/(t-r_1), with r_2 the other root. Then
```
t = r_1 + a_e(r_1-r_2)/(m²-a_e),
y_e=m(t-r_1).
```
Substitute this in the rational differential, sum the packet monomials separately in each channel, and compute a rational partial fraction antiderivative. Evaluate it on the lifted m arc. Each logarithmic difference uses the continuous logarithm along that arc of the corresponding rational factor; equivalently add its exact integer winding correction to any chosen endpoint log difference. Integration and endpoint selection therefore preserve the stated normal branch.

## Where can logarithms arise?

The two points above t=i are the only possible logarithmic poles, and their coefficients have opposite signs under y_e -> -y_e. At each branch root of Q_e, the local coordinate y_e gives W_e proportional to y_e² and dt proportional to y_e dy_e times an even analytic factor. The Laurent exponents of the differential there are even integers (starting at 2k-12), so there is no coefficient of dy_e/y_e. At each point over t=infinity the density in dt is O(t^(n+k-14)) with n+k<=12, so there is no residue. At t=0 the power in dt is 12-n-k>=0, hence regular. The conic parameter may have additional apparent poles from the variable change, but no new intrinsic residues.

A direct residue certificate at t=i can be obtained by substituting t=i+z and expanding the full rational differential on either branch with y_e(i)=+2 or -2. The largest denominator order from U_1^(-15/2) is fifteen, and ds/dt has a simple zero there; finitely many Laurent/Taylor coefficients suffice (through degree fourteen after stripping that denominator). The residue may cancel in a summed channel; this note does not assert whether it does. In particular each side/channel integral is an algebraic endpoint term plus at most one algebraic multiple of a logarithm of an algebraic cross ratio, with the transported winding convention.

The compatible Euler master is itself an algebraic multiple of a logarithm of an algebraic value. Consequently the anchor contact divided by pi is in the algebraic-coefficient span of products of at most two such logarithms. This is a genus-zero arithmetic upper description only. It does not decide irrationality, transcendence, or a physical contour relation.
