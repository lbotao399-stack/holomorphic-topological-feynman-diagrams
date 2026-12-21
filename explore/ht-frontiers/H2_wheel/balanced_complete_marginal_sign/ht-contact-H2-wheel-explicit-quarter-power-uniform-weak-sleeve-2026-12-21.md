# Effective uniform weak-rate approach to the complete split fibre

For the fixed phase-stripped physical Q/8 wheel, let \(L(b)=F(0^+,b)\) be the previously exact all-survivor weak limit in the same reduced Euler units. For \(b\in[b_0,b_1]\subset(0,\infty)\), set \(D=2+b_1+1/b_0\). For
\[
 0<a\le\min(1/2,b_0/2)
\]
the actual complete split fibre obeys the explicit, coarse bound
\[
 \boxed{\quad |F(a,b)-L(b)|\le 2^{100}D^{100}\|Q\|_1\,a^{1/4}. \quad}
\]
Here \(\|Q\|_1=1290912\) is the already reconstructed **original** source norm before compact star-factor division. This result controls the fully populated source, both split orientations, and every surviving rate in the indicated compact interval. The endpoint \(F(0^+,b)\) is the sum of regular bulk and both true layers, not a direct pointwise boundary trace.

## Term normalization and angular constant

For any source term use bright indices \(m=(m_x,m_y,m_z)\), dark indices \(n=(n_x,n_y,n_z)\), \(M=\sum m,N=\sum n\), and \(0\le m_i,n_i,k,l\le5\). The source identities give \(M,N\ge4\) and \(M+N+k+l=18\), hence \(\nu=21/2-M,\nu'=21/2-N\in[-7/2,13/2]\). Put \(i=5-m_x,j=5-m_y,h=5-m_z\) and the analogous \(i',j',h'\). The positive split weight of one signed source coefficient is
\[
 J_{kl}(a,b)\,a^{i+i'}b^{j+j'}\,
 \frac{x^i(1-x)^{i'}y^j(1-y)^{j'} z^h(1-z)^{h'}}
 {U^\nu V^{\nu'}},\quad
 U=byz+ax(by+z),\qquad V=U(1-x,1-y,1-z).
\]
The angular representation used in the directed shape boxes gives
\[
 J_{kl}(a,b)=2\beta_k\,T^{9/2}(1+b)^{l-k+3/2}(1+a)^{3/2}
 \int_0^1 u^{2l+2}(1-u^2)^{5-l}(T+u^2)^{-(6-k)}\,du,
 \qquad T=a+b+ab .
\]
The same \(J_{kl}>0\) appears in the exact limiting formula. For \(0\le a\le1/2\) and \(D^{-1}\le b\le D\), the uniform \(|J_{kl}|,|\partial_a J_{kl}|\le J_*=2^{30}D^{25}\) follows directly: \(D^{-1}\le T\le2D\), \(1+a\le2\), \(1+b\le2D\), \(\beta_k\le1\); the \(a\)-derivative relative to \(J_{kl}\) is at most \((9/2+6)(1+b)/T+3/2\le 2^5D^2\), by differentiating the positive resolvent under its integral. When the \(1+b\) exponent is negative its modulus factor is at most one. These estimates hold down to \(a=0\) for \(b\) in this compact interval.

## Away from the three exact leading classes

In the bright quadrant \(y,z\le1/2\), use \(y=axY/b,z=axZ\). The bright star is exactly \((ax)^2(Y+Z+YZ)\); the companion \(V\) lies between \(b/4\) and \(2D\). For the angular-free term the explicit shape and bright \(x\) powers are \(a^{M+1-n_x}x^{M-4}b^{j'-1}\). In the scaled integral use model monomial \(YZ\) if both \(Y,Z\ge1\), \(Y\) or \(Z\) if just one is \(\ge1\), and \(\max(Y,Z)\) on the small square. The ratio between \(Y+Z+YZ\) and that model is between \(1\) and \(3\), valid for either sign of \(\nu\). The lower square exponents are controlled by \(j+h+2-\nu=m_x+3/2\ge3/2\); the upper chart growth powers are
\[
 g_Y=[M-m_y-9/2]_+,\qquad g_Z=[M-m_z-9/2]_+.
\]
They are zero or positive half-integers, and \(g_Y+g_Z\le M-4\). Indeed if both active the sum is \(M+m_x-9\le M-4\); if only one is active it is \(\le M-9/2\); a zero sum is automatic. The two high bounds are \(Y_{\max}=b/(2ax)\ge1\), \(Z_{\max}=1/(2ax)\ge1\). Each high primitive costs at most \(2\) aside from its growth power; splitting into the five elementary pieces thus costs \(<2^{16}\) including the \(3^{|\nu|}\) comparison. The full bright-quadrant bound per unit source coefficient is at most
\[
 2^{60}D^{48}\, a^{M+1-n_x-g_Y-g_Z}.
\]
For this numeric constant one pays \(J_*\), \((4D)^7\) for the companion, \(D^6\) for \(b^{j'-1}\), \(D^{10}\) for the high-\(Y\) endpoint, and \(2^{16}\) for the split estimates. The remaining \(x\)-exponent is nonnegative. Outside the ordinary bulk class \(m_x=n_x=5\), the displayed \(a\)-exponent is \(\ge1/2\) except the bright class \(M=4,n_x=5\). If \(n_x<5\), the exponent is already \(\ge5-n_x\); if \(n_x=5\) and \(m_x<5\), the preceding cases for the growth sum give the stated result. Reflection treats the dark quadrant.

In a mixed quadrant, say \(y\le1/2, z'\equiv1-z\le1/2\), compare the two stars with \(y+ax\), \(z'+a(1-x)\) by factors in \([(4D)^{-1},4D]\), and drop the remaining numerator factors in \([0,1]\). The shifted integral
\[
 \int_0^{1/2} u^r(u+s)^{-\omega}\,du\le 2^{10}s^{-[\omega-r-1]_+}
\]
is valid here for \(0<s\le1/2, r\) a nonnegative integer, \(\omega\) one of the half-integers in the source range. Split at \(u=s\), using a factor \(2^7\) for the ratio to the larger of \(u,s\); the nonzero primitive exponent has absolute value at least \(1/2\). The gains are \(g=[9/2-m_x-m_z]_+\), \(g'=[9/2-n_x-n_y]_+\). Both \(i-g,i'-g'\) are nonnegative; when a gain is active the corresponding residual is \(1/2+m_z\) or \(1/2+n_y\). Consequently the residual \(a\) exponent is at least \(1/2\) except in the ordinary bulk class. The mixed bound is at most \(J_*(4D)^{14}D^{10}2^{20}a^{i+i'-g-g'}\le2^{78}D^{49}a^{i+i'-g-g'}\). The second mixed quadrant exchanges \(y,z\). Summing the nonleading quadrant estimates costs at most \(2^{80}D^{49}a^{1/2}\). The source replay independently audits these exact quadrant gaps for every row and the disjoint leading classes.

## Explicit bulk and layer remainders

For the ordinary bulk \(m_x=n_x=5\), the \(a\)-independent base shape and density have \(y,z\) endpoint exponents \(m_z-1/2,m_y-1/2,n_z-1/2,n_y-1/2\) and the \(b\)-factor \(b^{j+j'-\nu-\nu'}\le D^{24}\). The star correction factors are \((1+r_1)^{-\nu}\), \((1+r_2)^{-\nu'}\), where \(r_i\ge0\), \(r_1\le a(1/z+D/y)\), \(r_2\le a(1/(1-z)+D/(1-y))\). At most one of \(\nu,\nu'\) is negative because \(M+N\le18\). If one correction grows, expand the product deviation as its deviation times the bounded correction plus the deviation of the bounded correction. If neither grows the same estimate applies. For the weights one uses
\[
 |(1+r)^{-\nu}-1|\le 2^9\left(r^{1/4}+\mathbf1_{\nu<0}r^{|\nu|}\right),
\]
from \(r\le1\) and \(r\ge1\) separately. The extra powers are integrable with directed slack: the quarter power leaves every affected exponent at least \(-3/4\), and if \(|\nu|=M-21/2>0\), then \(M=5+m_y+m_z\) implies \(|\nu|\le\min(m_y,m_z)-1/2\). The dark case is identical. A beta integral with both endpoint exponents \(\ge-3/4\) is \(<16\) by splitting the unit interval at \(1/2\). Since \(r^p\) costs at most \(2^3D^4 a^{1/4}\) times the sum of those endpoint power corrections for \(p=1/4\) or \(|\nu|\), and \(|J(a,b)-J(0,b)|\le J_*a\), the full bulk error per unit source coefficient is \(\le2^{54}D^{53}a^{1/4}\).

For a leading bright layer \(M=4,n_x=5\), both \(a\)- and \(x\)-powers cancel in the rescaled chart, and \(\nu=13/2\). The remaining limiting \(b\)-factor is \(b^{j'-1-\nu'}\le D^{13}\) and the positive kernel is \(Y^j Z^h/(Y+Z+YZ)^{13/2}\). Its \((1+Y+Z)^{1/4}\)-moment is \(<2^{10}\) by the same five-way split: each active high variable has exponent at most \(-5/4\), and the small square has the prior exponent margin \(j+h+2-13/2\ge3/2\). The discarded complement of the actual \(Y,Z\) cut rectangle is bounded pointwise by \(4D\,a^{1/4}(1+Y+Z)^{1/4}\), via the indicators \(Y>b/(2ax)\), \(Z>1/(2ax)\). Within that rectangle the companion ratio \(V/b\in[1/4,2D]\) differs from one in absolute value by at most \(y+z+a(1+D)\). The signed deviation of the whole companion factor from one (including \((1-y)^{j'}(1-z)^{h'}\)) is bounded by
\[
 2^{23}D^{10} a^{1/4}(1+Y+Z)^{1/4}.
\]
Indeed its derivative in \(V/b\) costs at most \(2^{20}D^8\), the numerator powers cost at most \(5(y+z)\), and the radius \(y+z+a(1+D)\le 2D\) permits upgrading that linear bound to a quarter-power bound; finally \(y+z+a(1+D)\le a(1+D)(1+Y+Z)\). Multiplying the tail, companion, and angular errors gives at most \(2^{65}D^{48}a^{1/4}\) inside this chart. The row's other three quadrants satisfy the previously bounded \(O(a^{1/2})\) remainder. The reflected dark layer is identical. Thus a uniform larger constant \(2^{100}D^{100}\) bounds every row, with no cancellation in the remainder. Summing the exact source coefficients proves the displayed estimate.

## A concrete all-survivor weak sleeve

The prior exact weak-limit formula has both branches strictly negative. Its layer bracket is bounded above by minus the rational gap
\[
 \frac{756 b^2+2352 b+1356}{15(63b^2+70b+15)}.
\]
The corresponding prefactor is \(128\pi b^3/(19845\sqrt{1+b})\), so the complete weak limit obeys \(-L(b)>1/(1000D^6)\). For the latter comparison use \(b^3\ge D^{-3}\), \(\pi>1\), \(\sqrt{1+b}\le2D\), and \(63b^2+70b+15\le148D^2\); the remaining rational factor exceeds \(1/1000\).

On \(b\in[1/20000,100]\), \(D=20102<2^{15}\), \(\|Q\|_1<2^{21}\). Thus \(0<a\le2^{-7000}\) yields error \(<2^{-129}\), while the weak limit has magnitude \(>2^{-100}\), giving strict complete negativity. Combine this with the already stage-verified rate-ratio-independent small-simplex guard \(a+b\le10^{-4}\) for \(b<1/20000\), and the verified all-survivor \(b\ge100\) guard for \(b>100\): the slab \(0<a\le2^{-7000}\) contains no nonnegative complete fibre for any \(b>0\). The reflected slab is the same. Consequently, conditional only on those already separate two guard proofs, \([2^{-7000},100]^2\) is an **explicit** compact localization and the log radius \(R=5000\) suffices. This deliberately tiny sleeve width is not an estimate of the location of any actual zero, and does not settle the intervening sign.

The independent offline source replay at the same stem ending `-replay.py` completed EXIT0. Exact inventory: 188 bulk, 145 bright, 145 dark leading rows and 16332 other rows. It checks the nonleading half-power quadrant margins, separate leading correction slack, ‘weak Stieltjes’ gap polynomial, and the exact (2^{-7000}) arithmetic for (bin[1/20000,100]). The width statement for this compact survivor range itself does not rely on a joint-small guard; that separate guard is needed only to extend the sleeve to all surviving rates.
