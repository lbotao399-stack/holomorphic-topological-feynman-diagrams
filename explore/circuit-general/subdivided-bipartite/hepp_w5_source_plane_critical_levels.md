# Exact critical points and singular levels of the source-plane amplitude

Write K=L+C, with C the physically verified homogeneous real binary cubic and L still pending one exact coefficient. The cubic has exactly one simple real projective zero, so it factors over the reals as a real linear factor times a definite quadratic form. The real projective L-null and C-null lines are distinct by the irreducibility certificate. Multiplying the amplitude by a common positive scalar does not affect critical-point type. The following derivation uses the actual coefficients in whichever positive normalization is explicitly chosen.

## Normalize the highest form

Let alpha be the unique cubic-null slope t/s and c(z)=C(1,z). Put eta=alpha*s-t, A=-c'(alpha)>0, B=c''(alpha)/4, G=-C(0,1)>0. Then
`C=eta*(A*s^2+2*B*s*eta+G*eta^2)`.
The quadratic is positive definite: it has no real root and A>0. Set g=G-B^2/A>0. Define
`x=sqrt(A)*g^(-1/6)*(s+(B/A)*eta)`,  `y=g^(1/3)*eta`.
Then C=y(x^2+y^2). Write the original linear form as ell*s+m*t and let lambda=ell+m*alpha. In (x,y), L=p*x+q*y, where
`p=lambda*g^(1/6)/sqrt(A)`,  `q=-(m+lambda*B/A)*g^(-1/3)`.
The non-common-ray theorem gives lambda and p nonzero.

## Critical points, critical values, and Morse types

The gradient equations become 2*x*y+p=0 and x^2+3*y^2+q=0. In particular y cannot vanish. With u=y^2, one obtains
`12*u^2+4*q*u+p^2=0`.
If q<-sqrt(3)*abs(p), there are two positive roots
`u_±=(-q±sqrt(q^2-3*p^2))/6`.
For either root the two critical points are
`(x,y)=(-p/(2*y), ±sqrt(u))`,
with the sign chosen consistently in x. Transform back using eta=y*g^(-1/3), s=x*g^(1/6)/sqrt(A)-(B/A)*eta, t=alpha*s-eta. The Hessian has determinant 4*(q+6*u) and trace 8*y at a critical point. Thus u+ yields a local minimum at y>0 and a local maximum at y<0, whereas u- yields two saddles. These are local rather than global extrema, since K is unbounded in both signs.

By Euler homogeneity a nonzero critical point has L=-3*C, so K=-2*C=-2*y*(x^2+y^2). The two positive magnitudes are
`m_±=2*sqrt(u_±)*(-q-2*u_±)`.
They obey `m_+^2-m_-^2=4*(q^2-3*p^2)^(3/2)/27>0`, hence the four critical levels are distinct. At the minimum/maximum level the real critical point is locally isolated in that level set; at a saddle level it is an ordinary crossing of two real branches. All level sets are smooth at infinity because their leading cubic has only simple projective roots.

If q>-sqrt(3)*abs(p), there are no real critical points. Equality would produce two antipodal rank-one Hessian critical points: take v=(-x,y) in the Hessian kernel there and note D_v^3 C=6*y*(x^2+y^2) is nonzero, giving the local splitting form of a quadratic plus a cubic (a cusp in its singular level). This boundary cannot actually occur for the physical rational-pi linear form.

## Exact regime test without the square-root normal form

Using C=A0*s^3+B0*s^2*t+C0*s*t^2+D0*t^3, the projective gradient condition is m*C_s-ell*C_t=0. Its binary quadratic discriminant is four times
`G_X(m,ell)=(B0^2-3*A0*C0)m^2+(9*A0*D0-B0*C0)m*ell+(C0^2-3*B0*D0)ell^2`,
after removing the common pi^3. At X=pi^2, the cubic is a rational polynomial in X. Clear cubic denominators by 718502400 and specialize X=1 modulo 5, obtaining cubic coefficients (4,3,4,1). The resulting gradient discriminant form is m^2+4*m*ell+2*ell^2 modulo 5. At (m,ell)=(1,z) it has values (1,2,2,1,4) and at (0,1) value 2: no projective zeros. Gauss's lemma and homogeneous specialization give irreducibility over Q(X) in the two covector entries, just as for the cubic. Therefore G_X(m(X),ell(X)) is not the zero polynomial for the physical nonzero rational-polynomial covector; transcendence of pi^2 excludes a zero at the physical X. This excludes degenerate criticals without knowing the final orthogonal linear coefficient.

For a practical threshold take r=L(O)/L(D), with the published diagonal value L(D)>0, so ell=(1+r)/2 and m=(1-r)/2 up to the positive common scale L(D). Substituting into G gives a downward quadratic. Exact interval arithmetic isolates its two roots in
`r_- ∈ (-0.735324,-0.735323)`, `r_+ ∈ (1.726421,1.726422)`.
At r=0 the numerator of -q is strictly positive: m>0, lambda>0 since alpha>-1, and B>0 by certified cubic intervals. The sign of q cannot change within G>0 because there q^2>3*p^2. Consequently there are exactly four real Morse critical points if r lies between the two thresholds, and none outside. Equality is algebraically excluded. Their actual regime, positions and critical values require the full ear-Simpson orthogonal linear coefficient. The zero level is smooth regardless of that regime; its no-common-ray proof and topology are separate.

