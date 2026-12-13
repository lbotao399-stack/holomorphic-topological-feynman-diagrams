# Circular finite parts without a diagonal pole

The [integrator](ordinary.py) uses \(b=\bar z\), \(L_x=\log |z|^2\),
\(L_y=\log |1-z|^2\) and \(F=P_{01}-P_{10}=4\mathrm iD(z)\) in the
[graphical-function convention](../graphical/REPORT.md). Its seven integer
arguments in order give the coefficient of \(\epsilon^0\log^0\epsilon\) in

\[
\int_{\substack{\epsilon<|z|<1/\epsilon\\ |z-1|>\epsilon}}
 z^i(z-1)^j b^k(b-1)^l F^n L_x^p L_y^q\,\frac{d^2z}{\pi},
\qquad n,p,q\ge0,\quad n+p+q\le3 .
\]

Removing a strip along the real axis first gives the same value in the
absence of a diagonal pole. At fixed \(\epsilon\) the integrand is bounded
on this compact annular region.

## Boundary calculation

Use the shuffle product and the single-valued holomorphic primitive in
[sv.py](../graphical/sv.py). For example, with simple poles the primitive
of \(P_w/(z-a)\) is \(P_{wa}\), for \(a=0,1\). Integer powers reduce by
partial fractions and integration by parts. Call the full primitive \(H\).
The code checks its derivative exactly. Weight seven suffices since
\(2n+p+q\le6\). With positive boundary orientation,

\[
\int \partial_z H\,\frac{d^2z}{\pi}
=-\frac1{2\pi\mathrm i}\oint H\,db.
\]

In the local variables \(u=z,1-z,1/z\), respectively, set \(v=\bar u\).
Only equal angular powers after including the differential contribute.
Zero radial degree then fixes both Laurent powers. Brackets extract the
logarithm-free coefficient. The finite part is

\[
-[u^0v^{-1}]H(u,v)
+[u^0v^{-1}]H(1-u,1-v)
+[u^0v^1]H(1/u,1/v).
\]

At one the sign changes because \(db=-dv\). At infinity inversion
reverses orientation and \(db=-dv/v^2\). All three circles have
local radius exactly \(\epsilon\), including after inversion at infinity.
This retains the prescribed constant even for power or logarithmic
divergences. The transformations act on the primitive at each boundary
separately.

The rational antiholomorphic factor is constant under \(\partial_z\).
The implementation expands the primitive with that factor removed,
takes the holomorphic constant term using the tensor expansion of each
\(P_w\), and then multiplies back the antiholomorphic factor to take the
remaining coefficient. Single-valuedness combines the logarithms into
powers of \(\log(uv)\). Their constant terms can therefore be taken
separately.

## Simple-pole table

Column \(ac\) means the denominator \((z-a)(b-c)\). Each row includes
the factor \(F^n L_x^p L_y^q\). Write \(\zeta_s=\zeta(s)\).

| \((n,p,q)\) | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| (0,0,0) | 0 | 0 | 0 | 0 |
| (0,0,1) | 0 | 0 | 0 | 0 |
| (0,0,2) | \(4\zeta_3\) | 0 | 0 | 0 |
| (0,0,3) | 0 | 0 | 0 | 0 |
| (0,1,0) | 0 | 0 | 0 | 0 |
| (0,1,1) | 0 | \(-2\zeta_3\) | \(-2\zeta_3\) | 0 |
| (0,1,2) | 0 | 0 | 0 | 0 |
| (0,2,0) | 0 | 0 | 0 | \(4\zeta_3\) |
| (0,2,1) | 0 | 0 | 0 | 0 |
| (0,3,0) | 0 | 0 | 0 | 0 |
| (1,0,0) | 0 | \(-6\zeta_3\) | \(6\zeta_3\) | 0 |
| (1,0,1) | 0 | 0 | 0 | 0 |
| (1,0,2) | 0 | \(-20\zeta_5\) | \(20\zeta_5\) | 0 |
| (1,1,0) | 0 | 0 | 0 | 0 |
| (1,1,1) | 0 | \(-10\zeta_5\) | \(10\zeta_5\) | 0 |
| (1,2,0) | 0 | \(-20\zeta_5\) | \(20\zeta_5\) | 0 |
| (2,0,0) | \(-40\zeta_5\) | \(-20\zeta_5\) | \(-20\zeta_5\) | \(-40\zeta_5\) |
| (2,0,1) | \(-24\zeta_3^2\) | \(-24\zeta_3^2\) | \(-24\zeta_3^2\) | 0 |
| (2,1,0) | 0 | \(-24\zeta_3^2\) | \(-24\zeta_3^2\) | \(-24\zeta_3^2\) |
| (3,0,0) | 0 | \(63\zeta_7\) | \(-63\zeta_7\) | 0 |

## Exact checks

Run the following commands in this directory.

~~~sh
SV_WMAX=7 python -B ordinary.py
SV_WMAX=7 python -B ordinary.py --table
~~~

The first run checks 392 elementary finite parts. In particular the
angular mean of \(z^i b^k L_x^p/(z-1)\) selects one radial region,
inside or outside the unit circle. Both cases give
\(-(-1)^p p!/(k+1)^{p+1}\) for \(k\ne-1\), and zero for \(k=-1\).
Without the denominator the finite part vanishes.

All 80 table positions and 120 further cases agree with the full
[Laurent expansion](../graphical/expand.py) using each of the two
primitive directions, and with conjugation exchanging the rational
powers and giving sign \((-1)^n\). The program also checks 160
inversions and 101 reflections. These require local integrability at
the displaced cut, respectively \(j+l+n+p\ge-1\) at one and
\(i+j+k+l-n<-2\) at infinity. The second command prints all 80
coefficients as exact dictionaries.
