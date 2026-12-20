# Direct scalar K5 periods with a nonpositive conformal deficit

Let \(q=n/2\) be a half-integer with odd \(n\ge5\). Let \(\alpha_e\) be positive integral K5 indices in the strict convergence domain and \(\beta_e=q-\alpha_e\) the position powers. Put \(d_i=\sum_{e\ni i}\alpha_e-n\). If at least one \(d_i\le0\), the global scalar period belongs to \(\mathbb Q\pi^5+\mathbb Q\pi^7\). The previous additional conditions on the individual star powers are unnecessary.

## A single-star terminal inversion

Let the three pure-parity powers \((a,b,c)\), all integers or all strictly half-integers, be \(<q\), with total \(B>q\). They have at most one nonpositive entry. If \(c\le0\) is that entry, center inversion \(x\mapsto x/|x|^2\) at the associated terminal \(C\). Translate \(C=0\) before inverting. The two other terminal images are \(A',B'\) and the third point is the new origin. The Jacobian factor and the three original powers combine into the ordinary star with powers
\[
(a,b,n-B)
\]
at \(A',B',0\), multiplying the scalar by \(|A-C|^{-2a}|B-C|^{-2b}\). All resulting powers lie in \((0,q)\) because \(q<B<n\), where \(B<n\) follows from \(a,b<q\) and \(c\le0\). The transformed parity is unchanged and the sum is \(n-c\ge n\), so the previous positive-power uniqueness or above-uniqueness Laplacian recursion applies. Ordinary inversion here is an absolutely convergent change of variables; no regulator or Gamma of a nonpositive argument occurs.

The transformed shape lengths are \(1/|A-C|\), \(1/|B-C|\), and \(|A-B|/(|A-C||B-C|)\), and their perimeter is the original perimeter divided by \(|A-C||B-C|\). This pulls every monomial back to the same original Laurent alphabet of lengths and their perimeter. Positive star normalization uses Gamma factors at the actual positive powers after inversion; relative to the unnormalized measure \(d^n x/\pi^q\), an integer-power star always gives a rational Laurent function times \(\pi^{3/2}\), and a half-integer star times \(\pi^{-1/2}\), as the normalized latter factor is \(\pi\) before dividing out the three \(\sqrt\pi\) factors. All other factors are rational and are taken at positive arguments.

## Apply to the conformal chart

Take \(w\) with \(d_w=-k\), \(k\ge0\), and remove any other original point \(c\) using the convergent completion chart. The two remaining free stars couple by the polynomial \(|z-w|^{2k}\). The half-integer star at \(w\) has original powers \(\beta_{wi}\) for the three external terminals. The integer star at \(z\) has powers \(d_i\) of those terminals, possibly one already nonpositive. Every \(\beta_e\) is \(<q\), and every \(d_i<q\) by strict K4 convergence. Also \(\sum_i d_i=n\). Thus the two star power sums are
\[
B_w=n+k-\beta_{cw}>q+k,\qquad B_z=n+k-d_c>q+k .
\]
With fixed distinct terminals the polynomial bound gives absolute joint convergence of all tensor moments needed in the angular expansion below. An integer power \(d_i\le0\) improves ordinary local integrability at that terminal and does not alter this tail proof. No condition that exactly one of the original deficits be nonpositive is used.

## Exact tensor reduction in the two-star chart

Place the three fixed distinct terminals at \(0,e,f\). For noncollinear terminals define the \(2\times2\) Gram matrix \(G\) of \(e,f\), \(b(x)=(x\cdot e,x\cdot f)^T\), and \(r(x)=|x|^2\). The tangent-plane part of \(z\cdot w\) is \(p(z,w)=b(z)^TG^{-1}b(w)\), and the squared perpendicular radius is \(H(x)=r(x)-b(x)^TG^{-1}b(x)\). The two star measures before the polynomial insertion depend on perpendicular parts only through their lengths. In a power \((z\cdot w)^a\), independently average perpendicular angles in dimension \(n-2\). Odd powers vanish; the term of perpendicular degree \(2j\) yields
\[
\binom{a}{2j} \,p(z,w)^{a-2j}H(z)^jH(w)^j
\frac{(2j-1)!!}{\prod_{\ell=0}^{j-1}(n-2+2\ell)} ,
\]
with the empty-factor convention at \(j=0\). This is the spherical first-coordinate moment obtained by rotating one perpendicular vector onto the reference axis. Expanding \((r(z)+r(w)-2z\cdot w)^k\), a term \(r(z)^b r(w)^c(z\cdot w)^a\) has \(a+b+c=k\). After the angular average the degree in \(r(z),b(z)_1,b(z)_2\) is at most \(a+b\le k\), and the degree for \(w\) is at most \(a+c\le k\). This follows because \(p\) is bilinear and each \(H\) is at most quadratic in the indicated variables. Those three variables of each star are affine combinations of its three terminal squared distances. Thus every term is a product of independent scalar stars whose powers were lowered by nonnegative integers of total at most \(k\) per star. Angular contraction introduces at most \((\det G)^k\) in a common denominator.

Every scalar moment reduces to shifted powers still \(<q\), with sum \(>q\), and with unchanged integer or half-integer parity; each shift total is at most \(k\). Apply the single-star inversion if necessary. After independent angular integration, the only additional possible rational denominators are powers of the terminal Gram determinant. The original positive double integral stays bounded on each open distinct-terminal collinear face by the same local/tail argument, so all physical Gram factors cancel to full multiplicity before taking limits. Their product cancels in the polynomial ring, and the remaining Gram factor is the perimeter itself. This argument also covers the uncoupled \(k=0\) case.

The collected Laurent-perimeter density receives the product of the two unnormalized star factors, \(\pi^{3/2}\pi^{-1/2}=\pi\). The chart scale factors use the original \(\prod_e\Gamma(\beta_e)\), whose net power is \(\pi^5\), and the reduced angular measure contributes \(\pi^{-1}\). In particular, no star Gamma is ever attached to an unshifted nonpositive \(d_i\). The same common-cutoff terminal triangle formula gives the scalar two-channel period. This proves membership, not independent rational values for all these labels.


For clarity on all-face cancellation, for \(|e|=1,|f|=u,|e-f|=v\),
\[
4\det G=(1+u+v)(-1+u+v)(1-u+v)(1+u-v).
\]
After clearing the scalar Laurent denominators, consider a generic point on the open part of each physical collinear face, with all lengths nonzero and other face factors nonzero. The moment bounds apply uniformly on compact sets of distinct-terminal shapes, by disjoint local balls and the large-distance estimate \(|z-w|^{2k}\le 2^{2k}(1+|z|^{2k})(1+|w|^{2k})\). If a cleared numerator had too low an order of vanishing along that face, choose a generic real point where the leading coefficient is nonzero and approach from the interior, contradicting boundedness. The three linear face factors are prime and pairwise nonassociate, so full-order divisibility by each implies divisibility by their product globally, including their intersections. No boundedness is claimed at terminal collisions themselves; the final common-cutoff integral uses original absolute convergence there.

## Scope

At q17/2 this gives all 154,985 individually covered coordinates by direct analytic evaluation, without local elimination. A coordinatewise old-peel comparison is recorded separately. A positive-deficit input, in which all five \(d_i>0\), is not handled by this proof; the saturated boundary bypass and the giant rank problem remain separate.

## Replay

The [tensor and terminal-inversion examples](k5_nonpositive_deficit_examples.py) reproduce four independent exact q=13/2 table rows. The [coordinatewise comparison](k5_nonpositive_deficit_union.py) checks equality with the old direct-plus-local labels. The [positive-deficit pre-factor reconstruction](k5_q17_positive_deficit_residual.py) uses only 94,323 eligible source orbits instead of 207,396 and independently reproduces both original residual hashes, with 52,411 columns and 532,341 normalized rows. These are pre-factor results, and do not change the rank bound.
