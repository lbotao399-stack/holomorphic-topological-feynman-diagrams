# Optional endpoint multiplication in squared distances

The [symmetric evaluator](symmetric.py) changes the multiplication
order after the exact endpoint equations. Use `--fast` with
[the driver](calculate.py) for this multiplication together with
[integer collection](cascade.md) before the plane reduction.
Every step retains the original rational denominator and angular
normalization.

Use $b=\bar z$, $A=zb$, $B=(1-z)(1-b)$ and $W=z-b$. Then
$z+b=1+A-B$ and $W^2=(1+A-B)^2-4A$. In the
[ladder basis](../../zigzag-angular/spectrum.md) the letters $F,K$
are odd under reflection, while $G$ and the logarithms of $A,B$ are
even. In this calculation only one of the odd letters can occur in
each individual ladder term. The endpoint multiplication keeps
$F/W$ and $K/W$ as variables alongside $A,B,G$ and the two logarithms.

The ladder numerator is over $A^7 B^7 W^{13}$ after including one
additional factor of $A$ in its numerator. Write the numerator as
$W$ times a polynomial in the seven variables just listed. Indeed,
when a term contains one odd letter the coefficient of $z^i b^j$
equals that of $z^j b^i$. Without an odd letter the two coefficients
are negatives, and the diagonal coefficient vanishes. The code tests
these identities on the complete numerator. For $i>j$ factor out
$A^j$ and use either $z^{i-j}+b^{i-j}$ or
$(z^{i-j}-b^{i-j})/W$. As functions of the difference of the indices,
both sequences satisfy
$$
 p_{r+2}=(1+A-B)p_{r+1}-A p_r.
$$
Their initial pairs are $(2,1+A-B)$ and $(0,1)$ respectively.
A diagonal term with one odd letter uses $A^i$ once.

Each triangle numerator with pole powers $a,b_0,d$ in $A,B,W^2$
similarly acquires one factor of $W$ and the alignment
$A^{7-a}B^{7-b_0}(W^2)^{6-d}$. Here $a,b_0$ include direct powers
when the triangle is the second endpoint. Multiply the aligned
polynomials and add over all endpoint groups before returning to $z,b$.
Two factors of $W$ have been put aside. A product with $u$ copies of
$F/W$ and $v$ copies of $K/W$ uses the ordinary letters $F^u K^v$
and the factor $W^{2-u-v}$. The code requires $u+v\le2$ and restores
the common angular divisor $A^{14}B^{14}W^{12}$ in the original
[plane row constructor](../../zigzag-angular/multiply.py).
Any contact terms still use the [original contact formula](endpoint_ext.md).
