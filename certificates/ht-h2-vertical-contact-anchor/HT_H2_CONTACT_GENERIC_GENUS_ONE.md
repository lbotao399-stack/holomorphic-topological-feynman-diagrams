# Branch genus of the generic vertical-contact reduction

Fix A,E>0 on the imaginary ray and write a=iA, C=A+E. The projective coordinate is s=2q-1. Rationalize the square root b(q)=sqrt((1+s²)/2) by
```
s=(t-t^(-1))/2,   b=(t+t^(-1))/(2 sqrt(2)).
```
The first linear star U_1 is a nonzero constant times (1+a)+(a-1)s. Its numerator after multiplying by 2t is
```
P(t)=(a-1)t²+2(1+a)t-(a-1).
```
The real and imaginary pieces of the second linear star at the enclosed longitudinal pole are equivalently
```
W_e=L s-a/2+e C b,   L=-a(1-a)/(2(1+a)),   e=+1 or -1.
```
This follows from the x,z derivative difference -(a(1-a)/(1+a)), and from their imaginary sum -A at x=z. Its numerator after multiplying by 2t is
```
Q_e(t)=(L+e C/sqrt(2))t²-a t+(-L+e C/sqrt(2)).
```
Nonzero scales multiplying P and Q have no effect on the genus over an algebraic closure. The half powers in the longitudinal contour formula define the square root of U_1 W_e: all other powers are integral. Therefore the curve for each channel and side can be represented as
```
Y²=P(t)Q_e(t).
```
In this representation the square denominator t² has been removed; it causes no extra branch at zero or infinity.

The first discriminant is 8(1+a²)=8(1-A²), which is nonzero unless A=1. Its leading and constant terms are nonzero for A>0. The second discriminant is
```
a²+4L²-2C² = 2 a²(1+a²)/(1+a)² - 2C².
```
For A>0, A!=1 the first term on the right has nonzero imaginary part. For A=1 the expression is -2C². Hence the second quadratic never has a double root. Its leading and constant coefficients cannot vanish: Im L is nonzero for A!=1; at A=1, L=-1/2 and C/sqrt(2)>1/2. Neither quadratic has a root at t=0.

A first-star root must have s=s_A=(1+a)/(1-a). At that value L s_A-a/2=-a. If it were also a root of the second star, squaring e C b(s_A)=a would give
```
C²(1-A²)=-A²(1-iA)².
```
The left side is real, while the right side has imaginary part 2A³>0. Thus the quadratics have no shared root. For A!=1 the radical is a squarefree quartic, giving genus one on its smooth compact double cover. At A=1 the first quadratic has its double root at t=i, the remaining second quadratic does not vanish there, and the normalized curve has genus zero. This is a property of the radical; it does not show the particular signed meromorphic differential is non-elementary. Exact, logarithmic, or other special reductions of that differential are separate questions.

For the algebraic example A=2, E=A/2=1, so a=2i, C=3, and L=(-4+3i)/5, the curves are explicitly
```
Y²=[(2i-1)t²+(2+4i)t+1-2i]
   [((-4+3i)/5+e 3/sqrt(2))t²-2i t+(4-3i)/5+e 3/sqrt(2)].
```
The individual discriminants are -24 and (-522-96i)/25, with no shared root by the same exact calculation. This supplies an example of the algebraic curve, not of a nonzero elliptic period or an evaluation at these parameters. No statements about physical contours are inferred.
