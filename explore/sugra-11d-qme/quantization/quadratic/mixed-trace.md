# The noncube support map at the first five deviation degrees

Use the [count-four obstruction](mixed-four.md) at $T=11$ in ordinary degree twenty. On the noncubes $U$ it has a representative starting at signed deviation degree $-3$. This includes the changes from removing all earlier terms. At degree $-3$ the linear gauge calculation gives an upper bound of $6347$ on the remaining dimension before higher differentials. This degree counts deviations as in [the two-open calculation](mixed-shear.md), with the cubic parameters and shear dual of degree zero. The [signed length on the full frame](mixed-length.md) counts the cubic coefficients too.

## Supported coefficients

Put $V=D(I)\cup D(J)$ with $I=c^2-3bd$, $J=2c^3-9bcd+27ad^2$ and $Z=U-V$. Here $D$ means the principal open. In the degree-preserving part of the differential the [count range](mixed-four.md#the-range-after-restriction) gives
$$
 H^3(V)\longrightarrow H_Z^4(U)\longrightarrow H^4(U)\longrightarrow0 .
$$
All groups here use $\mathcal K=\ker\gamma^2$. The first arrow takes a Čech overlap class for $I,J$ to the corresponding supported coefficient. Indeed the two individual opens and their intersection have cohomology only in count two, and near $Z$ the same two equations cut out the support set-theoretically. On the normalized formal slice there, the shear and positive gauge pairs contract, so this arrow is the ordinary fraction map in the two remaining normal coordinates. The two translation residues are common to both sides. They are invariant under a change of paired coordinates, by the residue change-of-variables formula.

Keep these residues implicit. Write $f^{-r} h^{-s} \gamma^{-u}$ for the passive poles with $r,s\ge1$, $u=1,2$. Here $h$ is the determinant of the two translation columns followed by the Hessian coefficients, as in the [affine comparison](mixed-simple.md#affine-comparison-on-1). Write $Y_{n,i}$ for the coefficient of $y^it^{n-i}$ in $H_n$ for $n\ge4$. In a product of $k$ such higher coefficients, list the degrees in nondecreasing order as $n_1,\ldots,n_k$. A profile consists of this list and the three pole orders. Denote by $m$ the required homogeneous cubic degree of its coefficient and by $\omega$ the [shear weight](mixed-one.md#the-shear-character) on the product with that coefficient.

The two support degrees at $Z$ leave ordinary degree eighteen. The [letter table](mixed-four.md#the-letters-before-fixing-a-cubic) gives $(E,e)=(56,48)$, of which the translation residues supply $(-6,-2)$. The poles supply $(4r+2s+6u,2r-4s+2u)$ and half torus weight $3r+3s$. The remaining half torus weight is $2\omega-m-k$. Thus
$$
 \sum_{\ell=1}^{k}(n_\ell-3)=31-2r-s-3u,\qquad
 m=r+3s+2u-6-k,\qquad \omega=-3-r+u.                    \tag{1}
$$
The sum runs over the higher factors. Reflection follows from the count congruence. The deviation degree is $k-r-s-u$.

At $Z$ take $a=0,b=1$ by the formal shear and torus. At the central polynomial $y^2t$ the [binary gauge columns](singular-transition.md#the-binary-gauge-action) are distinct monomials. The $T_{j,l}$ have $t$ powers $j=0,\ldots,\lfloor(n-2)/3\rfloor$. The $z^pR^v$ columns with $2p+3v=n+2$ have $t$ power $p+v-1=(n-v)/2$ by the binary recursion. They cover the remaining powers up to $\lfloor n/2\rfloor$, and none vanishes by [exactness on vectors](mixed-simple.md#exactness-on-vectors). Set these higher $y$ powers to zero. This leaves $0\le i<\lfloor(n+1)/2\rfloor$ also formally at the support.

Put $N=17+2(k-r-s-u)$. For a monomial with retained indices $i_\ell$, the supported powers $c^{-j}d^{-l}$ have $j,l\ge1$ and
$$
           j+2l+\sum_{\ell=1}^k i_\ell=N .
$$
Indeed restoring $b^{m+j+l}$ gives weight $m+2j+4l$ on the cubic part. This proves the equation by (1). Thus $N\ge3$. The dual columns are the same higher monomials with $c^j d^l$, now with $j,l\ge0$ and right side $N-3$. Sort the indices for repeated degrees. These columns are finite since (1) gives $k\le25$ and $n_\ell\le28$.

## Rows from the overlap

For one higher factor use a row of weight $v$ from the [polynomial kernel calculation](singular-transition.md#transition-matrices-over-the-punctured-plane) at normalized $d=1,c=0$. Write its terms as $C_{ijk}Y_{n,i}a^j b^k$, where $i+3j+2k=v$. On $d\ne0$ substitute $t-cy/(3d)$ for $t$ and divide the cubic by $d$. The two normalized coefficients are $J/(27d^3),-I/(3d^2)$. Dividing the potential by $d$ preserves the column span after rescaling $z$ by the same factor in the binary formula. Undo the common scaling on the higher factor. Multiplication of the row by $d^v$ gives
$$
 \Phi_{n,v}
 =\sum_{(i,j,k)}\sum_{h'=0}^i
 C_{ijk}\binom{n-h'}{i-h'}
 (-c/3)^{i-h'}d^{h'}(J/27)^j(-I/3)^k Y_{n,h'} .                  \tag{2}
$$
The sums use the row terms and binomial expansion. Rows of equal weight are kept separately. These polynomials are shear invariant and annihilate the gauge columns by the calculation on the dense open. Their cubic degree is $v$ and their weight is $-v-n$.

Use $\Delta=(B^2-AC)/3$ in the [minor convention](mixed-top.md#rank-calculation), so $27d^2\Delta=J^2-4I^3$. For a product of the rows (2) take
$$
        \frac{d^p\Delta^q}{I^xJ^y}\prod_{\ell=1}^k\Phi_{n_\ell,v_\ell},
 \qquad
 p-2q=r-s-11-k,\quad
 2x+3y=\sum_{\ell=1}^k v_\ell+p+4q-m.                             \tag{3}
$$
Here $p,q\ge0$, $x,y\ge1$. The sum and product use the higher factors. These are precisely the two weight conditions of (1). The numerator gives a valid overlap coefficient even at $d=0$. We use the smallest possible $q$ for a lower bound.

On the support slice,
$$
 d=(c^2-I)/3,\qquad J=3cI-c^3,\qquad \Delta=(c^2-4I)/3 .
$$
For one dual column multiply its $c^j d^l$ by the corresponding higher monomial coefficient of the numerator in (3), obtaining $F$. Up to a common nonzero factor the residue of the resulting fraction is
$$
       [I^{x-1}J^{y-1}]\,[c^2]\big(F\bmod(c^3-3Ic+J)\big).          \tag{4}
$$
Indeed changing from $c,d$ to $c,I$ has constant Jacobian. Over $I,J$ the extension is free on $1,c,c^2$. At a regular value the residue sums $F(c)/(3c^2-3I)$ over the three roots, which is the quadratic coefficient of the remainder by polynomial interpolation. This identity extends polynomially. Equivalently, extracting $J^{y-1}$ in the expansion of $1/(c^3-3Ic+J)$ at infinity gives the residue with $y$th denominator power, up to the sign from using $J=3Ic-c^3$. All three roots specialize to zero at $I=J=0$.

Give $c,I,J$ weights $1,2,3$. The $Y_{n,h'}$ coefficient of (2) has weight $v+h'$. After extracting $c^2$, the polynomial in (4) has weight
$$
       \sum_{\ell=1}^k v_\ell +2p+2q+N-5
          =\sum_{\ell=1}^k v_\ell+p+4q-m-5 .
$$
Consequently each $J$ exponent fixes its $I$ exponent, and **each evaluation at $I=1$ and any $J$ is a combination of allowed rows**. This applies separately to each product when expanding a combination of rows with different $v$.

## Exact lower ranks

The [generator](mixed-trace.py) uses rational rows from the binary recursion and reduces coefficients modulo the prime $1000003$, checking all denominators. The [elimination](mixed-trace.cpp) takes the first 37 split values of $J$ in the range $3\le J<1000001$ at $I=1$. It selects powers of one linear combination of (2) per distinct jet degree, expanding their products by evaluation at the three roots. Omitted multinomial coefficients for repeated degrees are invertible column scalings since $k\le25$. The fixed seed only selects rows. Each pivot is obtained by field operations and certifies a lower bound in characteristic zero. Each accumulated entry before reduction is less than $2000\cdot1000003^2+3\cdot1000003<2^{64}$.

The [replay](mixed-trace.log) gives
$$
 \begin{array}{r|r|r|r|r}
 N & k-r-s-u & \text{profiles} & \dim H_Z^4 & \text{rank at least}\\ \hline
 3 & -7 &1111 &1111 &1111\\
 5 & -6 &1354 &14383 &14383\\
 7 & -5 &1612 &73427 &73427\\
 9 & -4 &1900 &240968 &240968\\
11 & -3 &2177 &602638 &596291
 \end{array}
$$
At the first four degrees all $329889$ supported coordinates are removed. At the last degree at most $513$ profiles remain. Since the remaining terms of the differential strictly raise deviation degree, subtracting full boundaries at each of the first four degrees proves the representative assertion. The [finite filtration](mixed-shear.md#the-two-restrictions-of-the-actual-inputs) accounts for induced changes at the later degrees. No vanishing of the actual obstruction at these later degrees is inferred.

With Python FLINT and C++20, run from this directory in a temporary build location.

```sh
build=$(mktemp -d)
c++ -std=c++20 -O3 mixed-trace.cpp -o "$build/trace"
python3 -IB mixed-trace.py > "$build/rows"
"$build/trace" < "$build/rows" | cmp - mixed-trace.log
```
