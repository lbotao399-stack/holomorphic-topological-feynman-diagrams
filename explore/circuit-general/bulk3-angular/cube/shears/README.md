# Cube 298 by conditioning at a short circuit

[Polynomial certificate](shear.py) · [Exact counts](shear.json) ·
[First responses](../currents/README.md) ·
[Original mixed calculation](../currents/weighted.md)

This gives a second level-eight reduction for the one unknown
coefficient of every mixed dipole power. It uses 166,306 strictly
convergent scalar periods. Of these, 42,489 have a positive arm from
4 or 5 to the completing vertex. Its power is always one. The
evaluation of this residual sum into period coefficients stays open.

## The conditional response

Keep $K,F,\rho,\delta$ and the normalized brackets of the
[mixed calculation](../currents/weighted.md). Use $t_0,\ldots,t_{11}$
for the twelve compressed resistances in the oriented
[dual order](../../cube_lift.py), and $u,v$ for the fractions of
$t_6,t_8$ on original labels 10 and 12. Ground position 5.
Writing $z=(t_6,t_5,0,t_9)^t$ and $s=t_6+t_5+t_9$, the dual
Laplacian on $0,\ldots,4$ is
$$
 \begin{pmatrix} A & -z\\ -z^t & s+t_{11}\end{pmatrix}.
$$
Write $Q=\det A,\ C=\operatorname{adj}A,\ H=Cz,\ P=sQ-z^tH$,
so that its determinant is $P+t_{11}Q$ and
$\delta=t_{11}Q/(P+t_{11}Q)$.

Set $b=(0,0,vt_8,t_{10})^t$. The scalar $V$ of the mixed calculation
is row 3 of the inverse applied to $(b,0)^t$. The leading block of
the inverse is
$$
 A^{-1}+(1-\delta)HH^t/(PQ).
$$
Consequently $V$ is affine in $\delta$ and its short-circuit value
at $\delta=1$ is $(Cb)_3/Q$. Define
$$
 I=\left\langle (Cb)_3/Q\right\rangle.
$$
Both contributions to this last observable are bounded. Each
is a conductance times the voltage across its edge for a unit
injection at 3 against the ground, after identifying 4 and 5.
The tree formula bounds the absolute current by one.

At fixed exterior and fixed $u,v$, the moments of $\delta$ are
$7/(7+k)$ in degree $k$. Thus
$$
 \langle\delta V\rangle
 =\tfrac79\langle V\rangle+\tfrac7{72}I,\qquad
 T=\tfrac{105}2 I-52\langle V\rangle .
$$
Substitution of $\langle V\rangle=15K/16-F$ gives
$$
 [Y_{57}(9,11)]_{ij}=F+
      \frac{3j-5i}{3(8+i+j)}(K-F-I).                       \tag{1}
$$

## Factoring the original numerator

Write $a_0,\ldots,a_{15}$ for the original resistances.
Use $t_6=a_6+a_{10}$, $t_8=a_8+a_{12}$, $t_{10}=a_{11}$
and $t_{11}=a_{13}+a_{14}+a_{15}$, leaving other labels below
10 unchanged. Set
$$
 \xi=(ut_6,0,vt_8,t_9+t_{10})^t,\quad L=ut_6+t_9,\quad
 M=\xi^tH-LQ.
$$
The 113,021-term original numerator is exactly
$$
 a_{15}^4 M J.
$$
Here $M$ has 168 terms and $J$ has 3,060. The certificate extracts
the displayed power in every term of the original determinant and
performs exact polynomial division with multiplication back in
thirteen variables. There is a further factorization. For a list
$(i,j,k,l,m,n)$ set
$$
 g(i,j,k,l,m,n)=a_i(a_k+a_l)a_n+a_ja_l(a_m+a_n)
                                  +a_la_n(a_k+a_m).
$$
The quotient of $J$ by $g(1,2,5,6,7,8)g(3,4,9,10,11,12)$ is integral
of degree nine with 83 coefficients $+1$ and 83 coefficients $-1$.
All six coefficient lists have separate digests in the receipt.

For any polynomial in the two shares use the averaging operation
$$
 \mathcal B[f]=t_6t_8\int_0^1\!\!\int_0^1 J f\,du\,dv .
$$
Original factors $a_6^i a_{10}^j$ against $u^p$ give
$t_6^{i+j+1}i!(j+p)!/(i+j+p+1)!$ including the Jacobian.
Use the same rule for the other pair. Integration over the three
fractions on the last chain gives $1/30$ and leaves $t_{11}^6$.
Integration in $t_{11}$ gives $W/7$ with $W=1/(P Q^7)$.
Hence in the gauge $t_0=1$, integrating over positive
$t_1,\ldots,t_{10}$ with ordinary product measure,
$$
             210 I=\int W\,\mathcal B[M(Cb)_3]/Q.             \tag{2}
$$

## A shear preserving the three missing edges

Before averaging define
$$
 R=\xi^t C b,\qquad r_k=(H_kR-(Cb)_k\xi^tH)/Q
 \quad(0\le k<4),\qquad r_4=R,\quad r_5=0.
$$
These are polynomials. Indeed the relevant two-row minors of the
adjugate are $Q$ times signed complementary minors of $A$.
The certificate divides each minor exactly. In particular
$$
 R H_3/Q=r_3+L(Cb)_3+M(Cb)_3/Q.                              \tag{3}
$$

Apply the infinitesimal change $x_i\mapsto x_i+\eta r_i(x_i-x_3)$
to the quadratic form at $t_{11}=0$. Write $G$ for its six-by-six
Laplacian before grounding. Comparing edge coefficients gives the
resistance variation on each available edge $e=ij$
$$
 D_e=t_e(r_i+r_j)+
 \begin{cases}
 (Gr)_k & \{i,j\}=\{3,k\},\\
 0 & 3\notin\{i,j\}.
 \end{cases}
$$
This follows by polarizing the two differences at $i$ and $j$
against their differences from 3. The first four entries
of $Gr$ equal $-b\,\xi^tH$. Thus no missing link to 3 is produced,
and the only translation terms are on labels $4,9,10$.
The absent links $05,24,45$ remain absent as well.

Congruence of the grounded matrix gives
$$
 D P=2(r_0+r_1+r_2+R)P,\qquad
 D Q=2(r_0+r_1+r_2)Q+2R H_3.
$$
For the second identity restrict to $x_4=0$. The variation there
is $-\eta R x_3$ in the fourth position, adding
$R(ze_3^t+e_3z^t)$ to the leading block, where $e_3$ is the
coordinate vector of site 3. Trace against $C$ gives $2R H_3$.

Let $c_e=\mathcal B[D_e]$. The product $W c_e$ has degree $-10$
in the eleven exterior variables. The divergence of these eleven
components restricted to $t_0=1$ equals the ten-variable divergence
of $W(c_e-t_ec_0)$ there, by Euler's formula. Thus (2) and (3)
give the following identity, with joint limits detailed below,
$$
\begin{aligned}
 14\cdot210 I={}&
 \int W\left(\operatorname{div}c-
 \mathcal B[16(r_0+r_1+r_2)+2R+14r_3+14L(Cb)_3]\right)\\
 &+\sum_{e=4,9,10}\int_{t_e=0}Wc_e .                       \tag{4}
\end{aligned}
$$
In particular the boundary terms have **positive** sign.

## Convergence of the divergence and the boundary terms

Insert $(t_3/t_0)^\epsilon$ with sufficiently small $\epsilon>0$
throughout (4). The derivative of this regulator adds
$\epsilon\,\mathcal B[r_3-r_2]$ inside the first integral.
All terms from $\mathcal B[r_i]$ and $\mathcal B[L(Cb)_3]$ satisfy
strict cuts at zero regulator. To check this, restore $t_{11}^6$
with multiplier seven to replace $W$ by the twelfth-variable
integral. For each monomial the eleven powers are exponents plus
one, and the last is seven. Complete by vertex 6 to give sum 16
at each label. All pairs have power below eight and all triples
have internal sum below sixteen, the
[full strict criterion](../../wagner/README.md#strict-cuts-including-negative-powers).
For (2) one can instead use the bounded-observable argument above
and strict cuts of the original bare terms. All these integrals
therefore have limits at zero regulator.

For a monomial in $\mathcal B[(Gr)_i]$ on label $e$ subtract one
from its power on $e$. This is the derivative when its exponent is
positive, and the face contribution when its exponent is zero.
The same test leaves only the equality $p_{36}=8$ in critical cases.
The regulator raises $p_{03}$ and lowers $p_{02}$ equally, making
$p_{36}=8-\epsilon$. All other inequalities remain strict.
The certificate checks each monomial before cancellation.

To justify the divergence with this regulator, integrate one
variable at a time. For positive exponents, the contribution of
a derivative on $W$ is bounded by $8W/t_e$ before multiplying
by the monomial, since both determinants are positive and affine
in $t_e$. For a term independent of $t_e$ the integral of
$-\partial_e W$ along the ray is the face value, by monotonicity
and decay. This case can occur only on the three translation
labels and the regulator is then independent of the variable.
For positive exponents the vanishing of the end flux follows also
from integrability after division by $t_e$, since on each ray the
terms are rational functions times a power. Fubini now applies.
The additional regulator term has zero limit.

## Exact critical pairs

For a monomial with powers $a$ before subtraction, multiply by
$\prod_j\Gamma(a_j)$, including label 11. Differentiation gives
the same multiplier as restriction to a face because
$(a_e-1)\Gamma(a_e-1)=\Gamma(a_e)$ if $a_e>1$ and $\Gamma(1)=1$.
The prefactor from (4) and restoring the last variable is $1/420$.
The usual position normalization still divides by $\Gamma(8)$.

The critical terms have total exponent five on $t_3,t_4,t_9,t_{10}$
before differentiation. In this degree the three entries of $Gr$
at $2,4,5$ sum to zero after averaging, coefficient by coefficient.
Indeed entries 0 and 1 vanish, the row sum is zero, and entry 3
has an extra factor on one of those four edges multiplying
$\mathcal B[r_k]$ whose minimum total degree there is five.
The certificate checks the zero sums directly. Pair each term
at 2 or 4 with the opposite coefficient at 5. This gives exactly
30,224 differences on the same nine-power list at vertex 3.

In each difference the two Gamma factors shifted by the regulator
are identical between terms. The
[critical difference identity](../currents/weighted.md#resolving-the-critical-differences)
applies at zero regulator. To pass to the limit under the integral,
use the two half-power bounds there, which pass strict cuts for
every pair and remain strict through a small closed regulator
interval. The integrand is dominated by the sum of the corresponding
endpoint bounds because the varying factor is a positive base
raised to $\epsilon$. The difference identity divides by seven.
The final archive thus uses common divisor $7\Gamma(8)=35,280$.
Every line lists 21 completed powers in lexicographic order,
followed by the signed rational coefficient. The sum with this
divisor is $I$ of (1).

~~~sh
python3 -B shear.py --archive /tmp/cube-conditional.gz | cmp - shear.json
~~~
