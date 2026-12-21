# The entire real angular cut forces an interior split-star zero

Let \(a,b\ne0\) be complex and \(t=a+b+ab\in(-1,0)\) real. Then the three projective precursor weights \(c=ab,a,b\) always admit a **strictly positive** real linear combination equal to zero. Consequently the bright split star \(U=ab\,xy+a\,xz+b\,yz\) has an interior positive-real split zero in \((0,1)^3\); it can be chosen with the companion star \(U(1-x,1-y,1-z)\ne0\). Thus the physical \(T\in(-1,0)\) angular-resolvent cut cannot be reached with the original real split domain free of bright-star zeros. This does not by itself determine the singularity, cancellation, or monodromy of the fully integrated analytically continued wheel.

## Exact positive cone proof

The equation \(t+1=(1+a)(1+b)>0\) gives \(b=(t-a)/(1+a)\), so \(a\ne-1\). If both rates are real, the weights are nonzero real and have both signs: if the rates have opposite signs this is immediate; if both are negative their product is positive; both positive would give \(t>0\). Thus take a strictly positive balancing combination.

If \(a\) is nonreal, set \(D=|1+a|^2\) and \(q=(1+t)/D>0\). Then \(\Im b=-q\Im a\) and
\[
 M=qa+b=\frac{tD-(1+t)|a|^2}{D}<0
\]
is strictly negative real. On the other hand, when \(q\ge1\),
\[
 P=q\,c+(q-1)b=qt-M=\frac{|a-t|^2}{D}>0;
\]
when \(q\le1\),
\[
 P=c+(1-q)a=t-M=\frac{(1+t)|a|^2}{D}>0.
\]
The positive and negative real combinations \(P,M\) balance after multiplying the first by \(-M>0\) and the second by \(P>0\). Explicitly, the resulting coefficients on the ordered weights \((c,a,b)\) are \((-Mq,Pq,P-M(q-1))\) when \(q\ge1\), and \((-M,Pq-M(1-q),P)\) when \(q\le1\). In both cases all three entries are strictly positive. This preserves the labeled split pairs.

## Real split locus and transversality

Given positive coefficients \(A,B,C\) on \((ab,a,b)\), realize them projectively as
\[
 (xy,xz,yz)=(A,B,C)\times \lambda^2
\]
by \(x=\lambda\sqrt{AB/C}\), \(y=\lambda\sqrt{AC/B}\), \(z=\lambda\sqrt{BC/A}\), with sufficiently small \(\lambda>0\). Then \(U=0\) in the split interior, while the companion tends to \(t\ne0\) as \(\lambda\to0\). If the weights are nonreal, \(a,b\) are real-linearly independent: their imaginary parts are nonzero and opposite, and \(qa+b=M\ne0\) has zero imaginary part; proportionality would force that same combination to vanish. Since the map \((x,y,z)\mapsto(xy,xz,yz)\) has invertible real logarithmic Jacobian (determinant \(-2\)) in the positive interior, \(U\) has real rank two at that split zero. The bright zeros are therefore transverse real codimension two locally (indeed the positive coefficient cone gives one projective ray). For real weights, \(U\) is real and the corresponding zero is a regular real hypersurface.

Separately, for every \(t\in(-1,0)\) the exact angular primitive has its old real-resolvent pole at \(s=\sqrt{-t}\in(0,1)\); its positive numerator is nonzero there. The result here shows that the angular pole and the uncut real split-domain star zeros are structurally simultaneous over the **whole** cut, not just an example near a special diamond boundary. A contour/cancellation result for the full signed integral would need to handle both. No unsupported claim that its integrated branch discontinuity is nonzero is made.
