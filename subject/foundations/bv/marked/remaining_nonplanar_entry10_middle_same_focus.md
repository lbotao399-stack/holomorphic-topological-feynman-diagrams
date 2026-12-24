# Same-focus middle blocks, exact radial/angle reduction and certified error

For entry 10, take two joint blocks with both positions in the same ball around focus \(0\) or unit \(p\). All directions and both radial orders are included; no generic compact Gauss tiling is used.

| Joint block | radius \(1/16\), certified signed interval | radius \(1/8\), full enclosure |
| --- | ---: | ---: |
| \(u,v\) both near \(0\) | \([-5.7695613,-3.2990484]\,10^{-11}\) | \([-2.4960940,2.4715233]\,10^{-7}\) |
| \(u,v\) both near \(p\) | \([-2.1978713,-1.7534525]\,10^{-8}\) | \([-2.2601157,2.2079886]\,10^{-5}\) |

The larger blocks are useful for **error budgeting** and are not assigned a sign. If using them, their nested signed blocks and both earlier tiny same-focus corners must not be added. Both opposite-focus corners remain outside these intervals. The prior exterior, annulus and separated positive box are disjoint from both blocks. The union of those previous covered pieces and these larger blocks remains certified in \([1.9279317,11.5187415]\,10^{-5}\); it is still not the whole graph.

## Local polynomial stars and radial geometry

For lower focus let \(w=r n\), \(l=Ln,q=Lp\), \(k=Bn\), \(\beta=z_p\), \(b=(1-2r\,n\cdot p+r^2)^{1/2}\), \(P=1+r+b\), \(j=(z_n+z_p)/P\), and \(w_b=1/(bP)+1/b^2\). Rewrite the explicit first-center normalized stars with
\[
 S'=-LB+l k(1+r/P+r^2 w_b)-q r k w_b,\quad S=S'/(bP),
\]
\[
 G'=r(r l-q)k j/(bP)-l k(\beta-rj)/P-(Le)k/P-(B\cdot e)((l+q)/P-l),
 \qquad W=jS+G'/(bP).
\]
The ordinary unweighted star is \(r^{-1}S\), the weighted star \(W\); hence \(r U=\det(G',S')/(bP)^2\), \(r^2 V=\det(W,Ln)\) at the lower focus. Under the established reflection \(w\mapsto p-w\), \(U\) changes sign, and the upper-focus analytic factor for \(rV\) is \(\det(z_p S-r W,L(p-rn))/b^3\). In the upper same-focus block the sign of the mixed normal also reverses, canceling the \(U\) reflection sign. The normalized \(u,v\) angular measures supply \(1/32\).

Write the two radii as \(r,\lambda r\), \(0\le\lambda\le1\), and include both orders. The normal denominator has exactly the same spherical Legendre projection as the comparable exterior, but the local series has no negative \(\lambda\) powers. The total radial measure after rescaling is \(r^4\,dr\) at the lower focus and \(r^3\,dr\) at the upper. Each degree-\(k\) coefficient is integrated exactly over both unit spheres and over \(\lambda\); the polynomial degree in the moving angular vectors again makes the multipole sum terminate. Then integrate \(r\) through the selected cutoff. The two leading exact coefficients after integrating both orders and \(\lambda\), before multiplying the common \(1/32\) and \(r\) integral, are \(-442688/52093125\) and \(-10391552/52093125\). A separate direct angular check uses the leading perimeter rows and finite Legendre kernel on product sphere quadrature at five ratios; both polynomial comparisons agree below \(8\cdot10^{-16}\). Higher coefficients use exact rational recurrences, not fits.

## Quantitative remainder at both radii

On the complex disk \(|r|\le2/5\), the geometric-mean disk lemma gives \(|b|\ge3/5,\ |P|\ge6/5,\ 1/|bP|\le25/18\). Uniform real-direction invariants obey \(|Bn|\le2,\ |Be|\le4\) and the determinant bounds in the comparable certificate. Thus \(S'\) coefficients in \(l,q,-LB\) are bounded by \(4,10/3,1\), and \(G'\) coefficients in \(l,q,Le\) by \(10,26/5,5/3\). These follow termwise from \(|j|\le5/3,\ |w_b|\le25/6\), and \(|1-1/P|\le3/2\).
* \(|rU|\le450\): use the determinant expansion with bounds \((25/18)^2[10(4+20/3)+(26/5)(12)+(5/3)(8+16+40/3)]<450\).
* \(|r^2V|\le49\) lower: wedge \(j S'+G'\) with \(l\) and divide by \(bP\), giving at most \((25/18)[(5/3)(4+20/3)+52/5+20/3]<49\).
* \(|rV|\le261\) upper: wedge \((\beta-rj)S'-rG'\) with \(q-r l\) and divide by \(b^4P\). Bounds for the two wedges are \(4+8/5+8+8/3\) and \(20+(4/5)(26/5)+(28/5)(5/3)\); multiply their weighted sum by \((25/18)(125/27)\), giving \(<261\).

In both radial orders the scale-free normal ratio is independent of complex \(r\) and bounded by 1 for real directions; endpoint diagonals are null. The scaled sources are bounded by 2 lower and \((7/5)(14/5)=98/25\) upper. Remaining explicit \(\lambda\)-weights are at most 1. For \(N=8\), cutoff \(\epsilon\), and radial exponent \(d=4\) (lower) or \(d=3\) (upper), the certified omission is at most
\[
 \frac{2M}{32}\,\epsilon^{d+1}\,
 \frac{(\epsilon/(2/5))^{N+1}}{(N+d+2)(1-\epsilon/(2/5))},
 \qquad M=2(450)(49) \text{ or } (98/25)(450)(261).
\]
The factor 2 is for the two radial orders. The short verifier adds that bound to the exact prefixes using outward conversion. The degree-eight generator takes arguments `8 zero` and `8 p` and takes about 70–100 seconds per order on the current computer. The exact leading-check and table verifier are fast. Outside these blocks, the two opposite-focus strips and the rest of the compact projected shape domain still need global budgeting; no full graph sign follows.

## Degree-nine refinement

One additional exact projected term (`9 zero` and `9 p` in the same generator) tightens the full radius-1/8 block enclosures to [-7.3672956e-8, 7.1215881e-8] at focus 0 and [-6.7433765e-6, 6.2221046e-6] at focus p. These are replacements of the first table entries at radius 1/8, not additions. With the previous disjoint pieces the covered union is [3.5313034, 9.9153697]e-5. The short sibling `-degree9-verifier.py` contains the exact additional rational coefficients and outward interval replay. The same global limitations persist.
## Replay

Run `remaining_nonplanar_entry10_middle_same_focus.py 9 zero` and `remaining_nonplanar_entry10_middle_same_focus.py 9 p` to regenerate all ten rational coefficients at both foci. The [degree-nine verifier](remaining_nonplanar_entry10_middle_same_focus_degree9_verifier.py) independently forms the rounded interval from the exact coefficients. The [leading check](remaining_nonplanar_entry10_middle_same_focus_leading_check.py) redundantly compares the leading angular terms by direct sphere quadrature. The [degree-eight verifier](remaining_nonplanar_entry10_middle_same_focus_verifier.py) records the first enclosures. Both exact degree-nine rays were cold replayed. The smaller nested blocks are not added to the covered-domain union.
