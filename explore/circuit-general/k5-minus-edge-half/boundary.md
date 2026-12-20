# Global boundary periods on \(K_5-e\) and \(K_5\)

These identities evaluate finite sums of **fully integrated projective
periods**, not only the one-variable elliptic fibres in [scale.md](scale.md)
and [k5_scale.md](k5_scale.md). They isolate a \(\pi^6\) direction in the
single-fractional-spoke sector of \(K_5-e\), and \(\pi^5,\pi^7\) in the
integer-index half-pole sector of \(K_5\).

Let \(U\) be the cotree polynomial. Given a positive lower pole \(q\), a
marked edge \(e\), and lower powers \(b\) with \(b_e=0\), write \(b_{-e}\)
for the indexed vector after edge contraction. The exact boundary
identity is
\[
 \sum_{C\ni e} I_{q+1}(G;b+\mathbf1_C)
 =\frac1q I_q(G/e;b_{-e}).
 \tag{1}
\]
The sum is over spanning cotrees containing \(e\).
Choose a positive projective gauge on any other edge and integrate
\(\partial_{t_e}U^{-q}\) against the \(t_e\)-independent remaining
monomials. In the positive interior \(U=A+t_e B\) with \(A,B>0\).
The primitive at \(t_e=\infty\) vanishes since \(q>0\) and \(B>0\);
at \(t_e=0\), \(A=U_{G/e}\) because the surviving cotrees correspond
to trees that contain \(e\). The sign on the derivative cancels the
sign of the lower boundary. All summands are positive, so Tonelli
justifies the integrations whenever the contracted period converges.
Here a separate exhaustive power-counting replay proves convergence
of each contracted and each upper input.

The edges are those of [the main note](README.md) for \(K_5-e\), or
lexicographically ordered for \(K_5\). The following rows specify all
the data in (1); [boundary-terms.tsv](boundary-terms.tsv) pins every
indexed term.

| Graph | \(q\) below | Marked edge | \(b\) | Upper terms | Contracted period | Upper sum |
|---|---:|---|---|---:|---|---|
| \(K_5-e\) | \(3/2\) | \(12\) | \((1/2,1,1,0,1,1,1,1,1)\) | 40 | \(2\pi^6\) | \(4\pi^6/3\) |
| \(K_5\) | \(3/2\) | \(01\) | \((0,1,1,1,1,1,1,1,1,1)\) | 75 | \(2\pi^7\) | \(4\pi^7/3\) |
| \(K_5\) | \(5/2\) | \(01\) | \((0,2,2,2,1,2,2,1,1,2)\) | 75 | \(\pi^5/3\) | \(2\pi^5/15\) |

In the \(K_5-e\) row the 40 labels form 20 automorphism orbits of
multiplicity two. Among them one orbit is the
[already evaluated uniqueness orbit](spoke.md) with representative
\((1/2,1,1,1,1,2,2,2,2)\). The period of that orbit is
\(-8\pi^2/3+2\pi^4/3\). Therefore the sum over the other 19
distinct orbits is \(8\pi^2/3-2\pi^4/3+2\pi^6/3\). In particular
at least one of those generic spoke periods does **not** belong to
\(\mathbb Q\pi^2+\mathbb Q\pi^4\); this follows from the
transcendence of \(\pi\), without identifying that individual orbit.

## Contracted periods: factors and independent checks

For a parallel pair with powers \(a,b\), substitute
\[
s=\frac{t_1t_2}{t_1+t_2},\qquad z=\frac{t_1}{t_1+t_2}.
\]
Then \(t_1=s/(1-z),\ t_2=s/z\), and the absolute logarithmic
Jacobian is \(ds/s\,dz/[z(1-z)]\). Multilinearity in the
parallel pair gives \(U_G=(t_1+t_2)U_{\rm red}\) with effective edge
\(s\). The new index is \(a+b-q\) and the multiplier is
\(\mathrm B(q-a,q-b)\). This holds separately for each parallel
pair in these contracted graphs.

At \(q=3/2\) the first row contracts \(12\), creating exactly the
two unit-index parallel pairs from the merged vertex to 3 and
to 4. The original \(02\) spoke carries the \(1/2\) index. The
second row contracts \(01\), creating a unit-index pair to each
of the three remaining vertices. Each merge gives index \(1/2\)
and factor \(\mathrm B(1/2,1/2)=\pi\). In both cases the reduced
graph is \(K_4\), with all three spokes \(1/2\) and all terminal
edges 1.

In the normalized \(q=3/2\) position integral of this \(K_4\),
the star powers are \(1,1,1\), so the unique star contributes
\(\Gamma(1/2)^3\) and adds \(1/2\) to each of the three terminal
position powers. The original terminal gamma factor is another
\(\Gamma(1/2)^3\), and the new terminal powers are all 1. With
two terminals fixed unit distance apart, the remaining ordinary
bubble is
\[
\int_{\mathbb R^3} \frac{d^3x}{\pi^{3/2}}\,
  \frac1{|x|^2|x-e|^2}
=\Gamma(1/2)\mathrm B(1/2,1/2)=\pi^{3/2}.
\]
The fixed angular factor \(1/\Gamma(3/2)=2/\sqrt\pi\) gives
\(2\pi^4\) overall, before the pair multipliers. Independently,
the perimeter-triangle route at \(q=3/2\) has prefactor
\(8\pi^2\) and the integral of \(1/(XYZ)\) on
\(X+Y+Z=2,\ 0<X,Y,Z<1\). The latter is
\[
 -2\int_0^1 \frac{\log(1-w)}{w(2-w)}\,dw
 =\tfrac32\zeta(2)=\tfrac{\pi^2}4.
\]

At \(q=5/2\) the \(K_5/01\) pair powers are \((2,1),(2,2),(2,2)\).
They give \(\pi/2,\pi,\pi\), respectively. The reduced \(K_4\)
has ordered spoke powers \((1/2,3/2,3/2)\) and terminal powers
\((1,1,2)\). Its position star therefore has powers \((2,1,1)\);
the terminal factors have powers \((3/2,3/2,1/2)\).
Fix the first terminal edge to unit length, let \(u,v\) be the
other two sides in terminal order, and let \(S=1+u+v\).
The star gives \(\pi^{3/2}/(uS)\); the terminal gamma product
is \(\pi^{3/2}/4\), with distance factor \(u^{-3}v^{-1}\).
After perimeter normalization the result is
\[
\frac{8\pi^2}{3}\int \frac{(1-X)(1-Y)(1-Z)}{X^3 Z^3}\,dX\,dY.
\]
Fix \(Z=w\) and integrate \(X\) from \(1-w\) to 1; with \(x=1-w\)
the last integral is
\[
\int_0^1\left[\frac{x\log x}{(1-x)^3}
                    +\frac{1+x}{2(1-x)^2}\right]dx=\frac14.
\]
Indeed subtract the derivative of
\(x^2\log x/[2(1-x)^2]\) and integrate the remaining
\(1/[2(1-x)^2]\) to the same endpoint cutoff. This gives
\(2\pi^2/3\) for the \(K_4\) core and \(\pi^5/3\) after the
three pair multipliers.

## Scope and replay

Multiplication by \(U/U\) moves each convergent term to the next pole order
with nonnegative cotree factors bounded by one. It preserves both
the integral-index lattice and the single-fractional-spoke lattice.
Consequently the mixed-spoke \(K_5-e\) span contains
\(\mathbb Q\pi^2+\mathbb Q\pi^4+\mathbb Q\pi^6\) for every
half-integral pole \(q\ge5/2\), using also the two uniqueness
witnesses at \(5/2\). The integral-index \(K_5\) span contains
\(\mathbb Q\pi^7\) at \(q=5/2\) and
\(\mathbb Q\pi^5+\mathbb Q\pi^7\) for every \(q\ge7/2\).
These are lower bounds, not claims of closure. In particular,
a physical numerator may only access a proper subspace of the
scalar moments studied here.

Run `python3 explore/circuit-general/k5-minus-edge-half/boundary.py`
to replay all cotree sums, reductions and strict power-counting
margins. The minimum on both sides of each of the three relations
is \(1/2\). The flag `--tsv` regenerates the indexed 190-row
table. The three position integrals in the code are independently
checked by the elementary formulae above.
