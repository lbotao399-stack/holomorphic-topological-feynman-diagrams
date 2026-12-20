# Two charged index coefficients at unequal ranks

**[P+C]** Use the [localization integral](massive.md) with ranks
$N_1,N_2$, signed levels $(k+h,-k)$, $k,h>0$, and chiral
trial charge $1/2$. Put $d=N_2-N_1$. For $k=h\ell$,
$\ell\ge1$ integral, take

$$
 -(k+h)<d\le k,\qquad
 (T_1,T_2)=(\ell m,(\ell+1)m),\qquad m\ne0.
$$

Here $T_1,T_2$ are the sums of the two sets of magnetic fluxes.
With $x$ counting $\Delta+J_3$, let $A,B$ in a character denote
the two fundamental $SU(2)$ traces. There is no term below

$$
 |m|\left(1-d+\frac{h\ell(\ell+1)}2\right).
$$

At this power and one power higher, respectively, the coefficients are

$$
 \boxed{\left(
 \mathbf 1_{\{N_1\ge\ell,\ N_2\ge\ell+1\}},
 \quad AB\,\mathbf 1_{\{N_1>\ell,\ N_2>\ell+1\}}
 \right).}
$$

The second term counts one meson on the remaining colours.
The charged block itself has a cancellation between scalars and
fermions. This result concerns the signed index. Its proof does
not assume a Hilbert series or a duality.

## 1. The cost of an opposite sign

It suffices to reverse all charges if $m<0$ and work at $m>0$.
The argument uses only $(k+h)T_1=kT_2>0$ until the block count.
At each threshold $j\ge1$ and sign $\sigma=\pm1$ let
$u_j^\sigma,v_j^\sigma$ count fluxes with $\sigma m_i\ge j$
at the first node and $\sigma\widetilde m_i\ge j$ at the second.
Write $w_j^\sigma=v_j^\sigma-u_j^\sigma$. For one such cut,
counting separated pairs in the bare exponent gives

$$
 u(N_2-v)+v(N_1-u)-u(N_1-u)-v(N_2-v)
 =(v-u)(v-u-d).
$$

Let $u,v$ now be the total **magnitudes** of the negative
fluxes at the two nodes. Then $v-u$ is the sum of $w_j^-$
over the negative cuts. Since the positive cuts sum to
$T_2-T_1+v-u$, the bare index exponent obeys

$$
 \epsilon_0-(1-d)(T_2-T_1)
 =\sum_{\substack{\sigma=\pm1,\ j\ge1\\\mathrm{signed\ flux\ thresholds}}}
 w_j^\sigma(w_j^\sigma-1)+2(1-d)(v-u).
$$

The last term can be negative. Subtract $(k+h)T_1/2$ from
the exponent of the letters and call the remainder $P$.
Count each matter letter of first-node charge $-1$ once,
each conjugate fermion once more, each derivative twice, and
add every absolute flux gap for matter and broken vector roots.
This is exactly $P$ by the central Gauss law. In particular
it is integral.

The negative colours of the first node require electric charge
$-(k+h)u$. Each unit is supplied by reversed matter or by a
vector crossing the negative cut $j=1$. For the second node the
requirement is $kv$ with the same two costs. In addition the
**combined** charge on all strictly positive colours is
$(k+h)u-kv$. This requires crossings of the positive cut $j=1$.
A root going from negative to positive pays for both cuts.
A reversed matter letter crossing a cut pays separately for
orientation and gap. Hence

$$
 P\ge \max\{(k+h)u,kv\}+\big|(k+h)u-kv\big|.
$$

For $v>u$ the right side is at least
$2k(v-u)+(k-h)u$ by taking $kv$ and $kv-(k+h)u$.
For $u>v$ it equals $2(k+h)(u-v)+(k+2h)v$.
Define the offset as the full exponent minus
$(k+h)T_1/2+(1-d)(T_2-T_1)$. Using $w(w-1)\ge0$ and,
on negative cuts for $u>v$, $w(w-1)\ge-2w$, one obtains

$$
\begin{array}{c|c}
 \text{case}&\text{lower bound on the offset}\\ \hline
 v>u &2(k+1-d)(v-u)+(k-h)u\\
 u>v &2(k+h+d)(u-v)+(k+2h)v\\
 u=v>0 &(k+h)u .
\end{array}
$$

Since $k\ge h$, every entry is at least two in the rank range
of the theorem. For $k<h$ the same exclusion holds if
$-(k+h)<d\le1$. Indeed in the first row $P\ge2$, by considering
$u=0$ and $u>0$ separately.

## 2. Only one positive block

At offsets zero and one all fluxes are nonnegative. Each
$w(w-1)$ is even and nonnegative, so $w_j^+\in\{0,1\}$.
There cannot be a single unit of gap cost. Such a letter
would have endpoints at adjacent flux values. At a flux value
$n$ with multiplicities $r_n,\widetilde r_n$, the required
combined charge is

$$
 n\big((k+h)r_n-k\widetilde r_n\big).
$$

At the two endpoints it would have to be $+1,-1$, forcing
both nonnegative values of $n$ to equal one. Hence all letters
have equal-flux endpoints, and the displayed combined charge
vanishes at every $n$.

For $n>0$ the two ranks must therefore be
$s_n(\ell,\ell+1)$. Since $w_1^+\le1$ there is exactly one
copy and its flux is $m$. At offset zero the dressing is pure
$A$ matter, using the arrow convention of [the flux sum](flux.md).
The [rectangular determinant](rectangular.md) with power $hm$
spans its character, proving the first coefficient.

More generally, if $h$ does not divide $k$, the reduced rank
difference $h/\gcd(k,h)$ exceeds one. No block fits $w_1^+\le1$.
Both coefficients vanish at offsets zero and one in the range
just proved, at any positive integral charge pair satisfying
the central constraint.

## 3. The cancellation at offset one

An extra reversed scalar needs one additional forward scalar in
the same block. In the zero block this yields exactly
$\operatorname{Tr}(A_i B_j)$ when both zero ranks are positive.
A conjugate fermion of forward charge can replace one forward
scalar only in the charged block. A reversed fermion costs two.

Within the charged block, the two competing spaces at offset
one have either one $B$ or one fermion conjugate to $B$.
The superpotential substitution from the latter to the former
uses, up to the invertible antisymmetric flavour pairing,

$$
 B\longmapsto A_1 B A_2-A_2 B A_1 .
$$

This is injective on polynomial expressions linear in the fermion.
Indeed at $A_1=(I_\ell\ 0)$ and $A_2=(0\ I_\ell)$ the entry in
row $i$ and column $j$ is $B^i{}_{j-1}-B^{i+1}{}_j$, with
out-of-range columns zero. Vanishing forces each diagonal to
be constant and zero at one end. The map is square of size
$\ell(\ell+1)$, hence invertible on a dense open set of pencils.
A polynomial coefficient vanishing there is zero everywhere.

The substitution is also onto in the required determinant
character. In the F-term quotient the [rectangular theorem](rectangular.md)
leaves only the pure forward determinant. Consequently every
expression in this character with one $B$ belongs to the ideal.
The other F-terms contain two $B$'s and cannot enter at this
degree. Projecting the preimage by Haar averaging preserves
the character. The two contributions cancel as flavour
representations. Charge reversal exchanges the two doublets,
leaving the answer unchanged.

## 4. Full integral checks

Run `python subject/physics/abjm/unequal.py`. The
[recursion](unequal.py) sums Weyl chambers, broken roots and
matter currents. It projects each zero-gap group using one
Vandermonde, valid after averaging permutations of the other
factors. For trace $A$ the symmetric-power characters obey
$\chi_{r+1}=A\chi_r-\chi_{r-1}$ with $\chi_0=1,\chi_1=A$.
The fermion polynomial uses $1-Bz+z^2$ for a forward letter
of weight $z$. The analogous formulas exchange $A,B$ for
reversed letters.

For a desired maximum offset the table in §1 bounds $v-u$.
The inequality for $P$ then bounds $u$ and $v$ individually.
For $k<h$, $v>u$, the code uses $P\ge k(v-u)$.
The [output](unequal.log) includes two [adjacent Page frames](page.md).
For $m=1$ and trace arguments $(3,4)$ it gives

$$
\begin{array}{c|c|rrrr}
 (N_1,N_2)&(k+h,-k)&[x^2]&[x^3]&[x^4]&[x^5]\\ \hline
 (2,2)&(2,-1)&1&0&-8&120\\
 (2,4)&(3,-2)&1&0&-8&120
\end{array}
$$

These trace arguments evaluate character polynomials. They
are independent of the unrefined check at $(2,2)$.
