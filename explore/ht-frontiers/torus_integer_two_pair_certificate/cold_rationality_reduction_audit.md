# Independent audit: every physical open two-pair common root is rational

**Inputs used:** the exact F and R normalized amplitude identities, determinant δ=±1 after orientation, 0<x<X, the established geometric bounds \(0<|t|<\min(1,7/D)\), \(c(t)\in(-21/32,-5/8)\), and the extreme aspect bound \(X^4<8x^5\) for a candidate. This audit provides a new finite scan in place of the earlier archived scan and a direct derivation of the balanced-difference reduction. It does not rederive these geometric inputs from the torus amplitudes.

Put \(S=x^2+X^2\), \(P=xX\), \(D=X^2-x^2\), \(d=X-x\), \(B=x^4+X^4\), \(C=S-2Pt\), \(W=xy+XY-t(xY+Xy)\), \(U=8W+5C\), \(h=1-t^2\), and \(A=(x+y)(x+2y)-(X+Y)(X+2Y)\). Then
\[
 F=3\delta S U+4\delta P^2h+52P^2A th,\qquad R=9BCU+8P^4h^2.
\]
At a common interior root, eliminating \(U\) and dividing by \(h\) yields
\[
 3BC(1+13\delta At)-2P^2Sh=0.
\]
Its constant is \(S(3B-2P^2)>0\), so the degree of \(t\) is at most two. This replaces the dependence on endpoint-sign tests for excluding degree three.

## Balanced sector independent verification

At the root put \(q=2P/S\), \(\alpha=U/C\) and \(b=(1-t^2)/(1-qt)\). Then \( -9\alpha=q^4 b^2/(2-q^2)\). For \(0<q\le1\), \(0\le1-q^4/(2-q^2)\le6(1-q)=6d^2/S\). For \(|t|\le7/600\), \(|b-1|\le |t|(1+|t|)/(1-|t|)\), hence \(|b^2-1|\le3|t|\). The endpoint Möbius subtraction gives
\[
36(Y-y)+23d=(9/2)d(\alpha+1/9)+36\delta(X+x)(1-t)/C.
\]
In the balanced sector \(d^3\le x^2/4\), \(x\ge300\), the first term is at most \(3d^3/S+(3/2)d|t|<3/8+21/(4x)\). The second is at most \(36(607/593)(X+x)/S<37/x\). Thus the left integer has absolute value less than one. Primitivity of the difference forces \((d,Y-y)=(36,-23)\). Substituting \(X=x+36,y=-(23x+\delta)/36,Y=y-23\) into F and R directly and taking their \(t\)-resultant gives degree 39 and rational roots −36 (multiplicity 8), −18 (2), 0 (8), and −16 (1) for δ=−1 or −20 (1) for δ=+1. Neither case has positive integer roots. The short replay below avoids reconstructing the original amplitude polynomials.

## Quadratic factor and dominance

With \(x\ge1000\), the residual unbalanced sector has \(d^3>x^2/4\), and \(D d^2>x^3/2>2S\) since \(X<2x^{5/4}\). Neither endpoint has \(U(\pm1)=0\): if it did, the primitive sum or difference vector (determinant ±1 against the first basis vector) would have positive horizontal coordinate 8 and vertical coordinate −5. The sum cannot have horizontal coordinate 8, and the difference with d=8 lies in the eliminated balanced sector.

At the physical root use \(y=xc-\delta(X-tx)/C,\ Y=Xc+\delta(x-tX)/C\). Direct expansion gives
\[
 A=-D(1+c)(1+2c)-\delta(3+4c)(2P-tS)/C+2Dh/C^2.
\]
The first term is at least \(3D/32\), the second has absolute value at most \(1/2\) (since \(C^2-(2P-tS)^2=D^2 h\)) and the last is nonnegative. Thus \(A\ge D/16\) here and is nonzero.

If an irreducible quadratic \(Q(t)=t^2+u t+v\) divides F and R, write \(F=f_3 Q(t)(t-s),\,R=r_4 Q(t)(t^2-u t+w)\). Using \(R/F=3BC/(\delta S)\) at both endpoints, \(f_3=-52P^2 A,\ r_4=8P^4\), and \(\kappa=-39AB/(2\delta P^2S)\), the two ratio equations are
\(1-u+w=\kappa(S-2P)(1-s)\) and \(1+u+w=\kappa(S+2P)(-1-s)\). Therefore \(u=-\kappa(S+2Ps)\), while the quadratic coefficient of F gives \(u-s=a=\delta/(13A)\). Consequently \(s=-\beta+(\beta-a)/(1+2\kappa P)\), with \(\beta=S/(2P)\). Since \(B\ge PS\) and \(A\ge D/16\), \(|1+2\kappa P|\ge39D/16-1>2D\); \(|a|<1\le\beta\), so \(|s+\beta|<\beta/D\). The estimate \(Dd^2>2S\) makes this error less than \((\beta-1)/2\), proving \(s<-1\), \(\beta/2\le|s|\le2\beta\), \(|h_s|\ge d^2/(2P)\), and \(S\le C(s)\le3S\). The same exact Möbius derivative shows \(|c(s)-c(t)|\le5/(2P)\), whence \(\alpha(s)=8c(s)+5\in[-1/3,1/12]\).

Direct substitution into F gives its two leading terms \((13/8)P^2sDh_s(3-2\alpha-\alpha^2)+104\delta^2P^2sDh_s^2/C(s)^2\). The bracket \(3-2\alpha-\alpha^2\ge2\); relative size of the second term is at most \(32|h_s|/C(s)^2\le8/P^2<1/2\). Their combined magnitude is at least \(E_0=(13/8)P^2|s|D|h_s|\). The remaining terms are exactly
\[
 \delta\{2P^2h_s(15-13h_s S/C(s))+\alpha[3SC(s)+26s h_s P^2(sS-2P)/C(s)]\}.
\]
Their absolute values divided by \(E_0\) are bounded respectively by \((32/13)(15/\beta+26\beta)/D<101\beta/D\), \((192/13)S/(Dd^2)<15S/(Dd^2)\), and \((16/3)(\beta+1)/D<11\beta/D\). For the first use \(|h_s|S/C(s)\le(4/3)\beta^2\le2\beta^2\); for the other two use \(E_0\ge(13/64)S Dd^2\) and \((|s|S+2P)/C(s)\le\beta+1\). Their sum is strictly less than \(112/(xd)+120/x^{3/4}<1\), because \(\beta/D\le1/(xd)\) and \(S/D\le X/d\). This contradicts \(F(s)=0\).

## Direct resultant replay (Python/SymPy)

Standalone [exact replay](verify_cold_rationality_1.py).

## Independent small-coordinate replay (Node.js)

For x≤1045 use the extreme aspect bound to bound X. At each coprime pair, Bezout gives either determinant sign and all remaining choices are integer shears (y,Y)↦(y+kx,Y+kX). The monotonicity of \(c\) is exact (its derivative has sign δ). Evaluating at \(\pm\min(1,7/D)\) therefore yields an interval of candidate k from the physical c range. Endpoint and zero polynomial factors are removed, since physical roots exclude them; finite-field gcd with both degrees preserved then verifies a nonzero integer resultant. Tested 2,491,926 horizontal pairs, 155,759 signed/sheared polynomial pairs, 0 unresolved. Prime histogram 101:143966, 103:11038, 107:710, 109:41, 113:4.

Standalone [exact replay](verify_cold_rationality_2.cjs).
