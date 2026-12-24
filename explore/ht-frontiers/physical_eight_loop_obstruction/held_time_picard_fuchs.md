# Eight-loop held-time elliptic sector: exact connection, second jet, and genuine order two

Vary the internal held time \(\tau=t_{89}\) as in [the held-time derivative certificate](held_time_gauss_manin.md). The source, oriented cut and unique exterior term stay fixed. The object below is the elliptic de Rham section extracted by two genuine physical w monodromies and then differentiating the moving w cutoff. Its cycle periods as functions of \(\tau\) are not the original partially integrated \(\Pi\) or its later definite integrals. This note gives an exact two-dimensional connection, its scalar reduction, independent modular checks of the new second jet, and an irreducibility argument robust under finite base changes.

## Exact two-by-two Gauss–Manin connection

Write \(Y^2=q(w,\tau)=g(w,\tau)L_1(w,\tau)\), with q cubic and generically squarefree, and use the standard basis \(e_i=w^i\,dw/Y,\ i=0,1\). All calculations are over \(\mathbb Q(\tau)(w)\); a prime below is a w derivative and a dot is a \(\tau\) derivative. Let
\[
 P_i=\big[w^i\dot q\, (q')^{-1}\big]\bmod q,\qquad \deg P_i\le2 .
\]
Then
\[
 \nabla_\tau e_i
 =d_w(P_iY/q)+
 \frac{P_i q'-w^i\dot q-2qP_i'}{2q}\,\frac{dw}{Y}.
\]
Indeed differentiating \(w^i/Y\) at fixed projection gives \(-w^i\dot q/(2qY)\), while \(d_w(P_iY/q)=[P_i'-P_iq'/(2q)]dw/Y\). The choice of \(P_i\) removes all poles of the remainder at q's roots, and the numerator has degree at most 4, making the quotient affine. The constant and linear coefficients of this affine quotient are the i-th column of the exact rational matrix \(\Gamma\). This provides an exact formula evaluable via one polynomial inverse of degree 3, without listing large expanded rational functions. Connection denominators are confined to the cubic leading factor and discriminant loci by this construction. For a coefficient column v in the basis \(e_0,e_1\), the covariant derivative is \(D v=\dot v+\Gamma v\).

For the physical section \([\omega_\tau]\), write \(v_0=[\omega_\tau]\), \(v_1=Dv_0\), \(v_2=Dv_1\). The exact first-jet independence already verified at \(\tau=1\) makes \(v_0,v_1\) a cyclic basis over \(\mathbb Q(\tau)\). Therefore
\[
  v_2=a v_0+b v_1,\qquad
 a=\frac{\det(v_2,v_1)}{\det(v_0,v_1)},\quad
 b=\frac{\det(v_0,v_2)}{\det(v_0,v_1)}.
\]
For any flat elliptic cycle \(\gamma\), the period \(p=\int_\gamma\omega_\tau\) satisfies the exact scalar operator \(p''-b p'-a p=0\), where these derivatives are in \(\tau\). The displayed determinant recipe and connection give the operator over the exact rational function field; they do not assert absence of apparent singularities of this scalar basis. A universal common operator of order 1 is impossible by de Rham period pairing and cyclicity.

## Exact second jet, connection values, and varying moduli

Expand at physical \(\tau=1\) with \(h=\tau-1\): \(q=q_0+hq_1+h^2q_2+\cdots\), \(R=R_0+hR_1+h^2R_2+\cdots\). The actual second derivative of the representative, in the fixed w projection, is
\[
 \left(2R_2-R_1q_1/q_0-R_0q_2/q_0+
                  3R_0q_1^2/(4q_0^2)\right)\frac{dw}{Y_0}.
\]
In particular the factors of 2 distinguish true derivatives from stored Taylor coefficients. The second shape jet lives in a three-term truncated ring. Rank-one dependence of each determinant and adjugate input is affine in h; multiplying the hafnian terms, residue expressions and q factors in the ring produces their actual quadratic coefficients. The rational second-derivative differential has poles only over the cubic branch roots and infinity, is odd and of second kind, is \(O(w^{-1})\) in its numerator coefficient at infinity, and its denominator divides \(L_1^9g^{12}\) (two differentiations add at most two to each finite pole order). Principal-part reduction as before uses \(S=N/(L_1^9g^{12})\) with \(\deg N\le32\), plus the two affine modes, an exact rank-35 system.

The two prime replays give the following at \(\tau=1\) (all matrix columns ordered \(e_0,e_1\)):

| Prime | \(v_2\) | PF \(a,b\) | \(\Gamma\) columns | \(j,j'\) |
|---|---|---|---|---|
| 1000003 | (523523,591002) | (594461,683009) | (129702,996775), (857061,570940) | (243307,850074) |
| 1000033 | (976567,514496) | (763486,117924) | (820780,96108), (294169,239340) | (402180,215025) |

The j values use
\[
 j=256(B^2-3AC)^3/(A^2\,\mathrm{disc}_w(q))
\]
for \(q=Aw^3+Bw^2+Cw+D\), with exact Taylor arithmetic in \(\tau\). In particular the moduli derivative is provably nonzero, not merely a change in the numerator of an isotrivial curve. The rank and nonzero results are exact characteristic-zero consequences of unit minors and explicitly valid inversions, not rational reconstruction.

## Every nonzero cycle period has order two after finite base change

As \(j(\tau)\) is nonconstant, make a finite algebraic base change labeling the three roots and adjoining the necessary scaling square root. The elliptic curve then becomes a pullback of the Legendre family with nonconstant Legendre parameter \(\lambda\), the root cross-ratio. Any nonconstant map from the normalized algebraic base curve to the \(\lambda\)-line is finite on compactifications; away from finitely many points it is an unramified covering. Thus the image of its fundamental group in that of the Legendre smooth base has finite index (removing additional branch values does not reduce the generated downstairs loops after projection). The same holds after any further finite nonconstant base change.

The two Legendre degenerations at \(\lambda=0,1\) give nontrivial Picard–Lefschetz transvections (or their nonzero powers) on the two vanishing cycles obtained by lifting the arcs between 0 and \(\lambda\), and between \(\lambda\) and 1. These cycles have intersection \(\pm1\), so their invariant lines differ. A finite-index monodromy image contains nonzero powers of both loops, and both still have distinct unique invariant lines. Hence the rank-two local system stays irreducible on any such finite cover. An algebraic twist from the initial family is removed by the same finite square-root base change; irreducibility on that subgroup suffices.

Now let \(p_\gamma\) be a nonzero period of the actual section. The map from flat cycles to period germs is injective: if \(p_\gamma\) vanishes identically, both its value and derivative vanish at a point where \(v_0,v_1\) span de Rham, so nondegenerate period pairing forces \(\gamma=0\). If \(p_\gamma\) satisfied a first-order homogeneous scalar linear differential equation with meromorphic algebraic coefficients on a finite base cover, continuation around every loop there would multiply this solution by a constant. Injectivity would force the same invariant line of flat cycles, contradicting irreducibility. Hence all such nonzero elliptic periods have minimal homogeneous order two, not merely a common order-two bound. This is a result about the elliptic section recovered by graph monodromy, not a scalar order determination for the full unvaried graph primitive.

## Analytic transversality under ramification

Let locally \(\tau-\tau_0=c(t-t_0)^e+\cdots\) be any nonconstant finite base change at a regular smooth fibre where \(\det(v_0,v_1)\ne0\), with \(c\ne0\). In a horizontal frame,
\[
 v_0(\tau(t))=v_0(\tau_0)+c(t-t_0)^e v_1(\tau_0)+O((t-t_0)^{e+1}).
\]
Thus at ramification the first transverse derivative is exactly order e, not lost; its transverse coefficient is \(e!c\,v_1(\tau_0)\). Generically \(\det(v_0,D_t v_0)=\tau'(t)\det(v_0,D_\tau v_0)\), so cyclicity is stable as well. Pullback by any finite cover in w preserves independence of the two fibre classes by normalized trace; on smooth families the morphism is compatible with the connection after omitting singular parameters. None of these finite-cover facts imply the obstruction survives a *definite integration* over \(\tau\).

## Replay (both primes)




## Cup-pairing trace and rational Wronskian check

Let A denote the leading coefficient of the cubic q. The de Rham cup pairing of \(e_0,e_1\) is \(\pm4/A\) according to orientation convention: with local variable \(u=w^{-1/2}\) at the unique infinity, \(e_0=-2\,du/\sqrt A+O(u^2)du\), \(e_1=-2u^{-2}du/\sqrt A+O(1)du\), and the product of a local primitive of \(e_0\) with \(e_1\) has residue \(4/A\). The pairing is preserved by Gauss–Manin, hence \(\operatorname{tr}\Gamma=-A'/A\) (derivative here in \(\tau\)). Direct exact check of the modular connection matrices gives trace 700642 modulo 1000003 and 60087 modulo 1000033, agreeing with the independent leading-coefficient jet. If \(\Delta=\det(v_0,v_1)\), differentiation using \(Dv_0=v_1,\ Dv_1=a v_0+b v_1\) gives \(\Delta'=(b-\operatorname{tr}\Gamma)\Delta\). Thus the actual scalar operator's first derivative coefficient is
\[
 b=\partial_\tau\log(\Delta/A),
\]
and the Wronskian of any two independent flat-cycle periods is a nonzero constant times the rational function \(\Delta/A\). This is compatible with, and explicitly controls, the analytic transversality at finite base changes; the extra factor \(\varphi'\) is precisely the Wronskian chain rule.

This check is included in the replay.

## Replay

With the repository's `code/` directory on `PYTHONPATH`, run `python held_time_picard_fuchs.py 1000003` and `python held_time_picard_fuchs.py 1000033` from this directory (requires SymPy). The replay includes the cup-pairing trace check.
