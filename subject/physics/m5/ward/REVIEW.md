# Independent audit of the holomorphic M5 Ward identity

Codex `m5_ward`, 2026-12-20. Continuous Chevalley–Eilenberg cochains of the formal Lie superalgebra, trivial complex coefficients.

## Bulk bracket

[Raghavendran–Williams](https://arxiv.org/abs/2210.07910v1), (2.7), (2.8), (3.15)–(3.17), (4.6)–(4.7) and Proposition 4.2. [Hahner–Raghavendran–Saberi–Williams](https://arxiv.org/abs/2410.08176v2), §6.4.2, (118), identifies the twisted stress-tensor symmetries. Their reference [SW25] announces separate work on anomalies.

In the ordered tangent and normal coordinates $z,w$, let $p,q$ be tangent covectors. The generating waves have even polarizations given by tangent vectors $v,y$ and traceless two-by-two matrices $A,B$. Odd polarizations are tangent covectors $\alpha,\beta$ tensored with spin doublets $u,s$. The lifts into the bulk are

$$
\begin{aligned}
X_v(p)+A(p)
&=e^{p(z)}\left(v+\left(A^{\mathsf T}-\tfrac12p(v)I\right)w\right),\\
O_{\alpha,u}(p)&=d\left(e^{p(z)}(u^{\mathsf T}w)\alpha\right).
\end{aligned}
$$

Here the two vector components in the first line act on $z$ and $w$ respectively. At $w=0$ both test vectors are tangent and the closed two-form restricts to zero on tangent pairs. Thus (2.8) pulls back to zero.

With $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ and $\epsilon(u,s)=u^{\mathsf T}Js$, let $Z$ satisfy $\iota_Z(dz^1\wedge dz^2\wedge dz^3)=\alpha\wedge\beta$. In the product of the two odd forms, suppress $e^{(p+q)(z)}$. The terms with two and one normal differentials are

$$
\begin{aligned}
&-\epsilon(u,s)\alpha\wedge\beta\wedge dw^1\wedge dw^2,\\
&dz^1\wedge dz^2\wedge dz^3\wedge
\left(q(Z)u(s^{\mathsf T}w)-p(Z)s(u^{\mathsf T}w)\right)^{\mathsf T}dw .
\end{aligned}
$$

The transpose of the normal vector coefficient is $(q(Z)s u^{\mathsf T}-p(Z)u s^{\mathsf T})J$. Its trace is $(p+q)(Z)\epsilon(u,s)$. Subtracting half this trace times $I$ gives the current below. In input order $p,q$, every output has momentum $p+q$.

$$
\begin{aligned}
[X_v,X_y]&=X_{q(v)y-p(y)v},&
[X_v,B]&=q(v)B,&
[A,B]&=AB-BA,\\
[X_v,O_{\beta,s}]&=O_{(q(v)-p(v)/2)\beta+\beta(v)p,s},&
[A,O_{\beta,s}]&=O_{\beta,As},\\
[O_{\alpha,u},O_{\beta,s}]
&=X_{-\epsilon(u,s)Z}
+\tfrac12(q-p)(Z)(u s^{\mathsf T}+s u^{\mathsf T})J .
\end{aligned}
$$

The mixed brackets follow by taking the Lie derivative of the displayed potential and then applying $d$. Both checkers clear the common denominator by evaluating twice the bracket.

## Ordinary continuous cohomology

Keep the linear vector jets and constant currents. Their infinitesimal actions on absolute cochains are null-homotopic by the Cartan identity. The lift of twice the tangent Euler field acts on degree-$d$ inputs $X,A,O$ with weights $2d-2,2d,2d-1$. Continuous cochains on formal series use finite jets. Nonzero total weights contract by Euler insertion divided by the cochain weight. The zero-weight space in each degree is finite dimensional. Complete reducibility for $\mathfrak{sl}_3\oplus\mathfrak{sl}_2$ therefore reduces the calculation to invariants, without imposing horizontality.

Separate $t$ constant tangent vectors from $m$ other inputs. The decreasing filtration by at least $m$ other slots has differential components changing $(m,t)$ by $(0,1),(1,0),(2,-1)$. The first is translation transport modulo constant vectors. In the multilinear dual, each nonconstant vector jet gives the positive-degree ideal in its momentum and each other slot is free. Write $R$ for the polynomial ring in the $3m$ momentum coordinates, $I$ for the product of the vector-slot ideals, and $P_{\rm tot}$ for total momentum. Suppress the finite polarization factors. Up to reversal of degree by the top exterior power, translation transport is the Koszul differential for the three entries of $P_{\rm tot}$ on $I$.

For $m\ge3$, only $t=3$ survives.

1. Each vector ideal has a free resolution of length two by truncating the Koszul resolution in its own three variables. Tensor over the separate slots. If $x$ inputs are vectors, the length is $2x$. Specialize to $S=R/(P_{\rm tot})$, of dimension $3(m-1)$. This computes the same positive Tor groups as the translation Koszul complex.
2. Off the origin, eliminate a nonzero momentum. A vector ideal in the eliminated slot is locally free of rank one there and its resolution splits. The remaining complexes resolve ideals in independent variables. All positive homology is supported at the origin.
3. For a specialized free complex of length $L\le3(m-1)$, suppose the highest nonzero positive homology occurs at $i$. It embeds into the cokernel of the next differential. The tail resolves that cokernel in length $L-i$, so its depth at the origin is at least $3(m-1)-L+i>0$. This excludes a nonzero finite-length submodule. Apply this with $L=2x$.
4. To identify the top quotient $I/P_{\rm tot}I$ with its image in $S$, repeat for $R/I$, appending the inclusion in $R$. Now $L=2x+1$ suffices whenever $m\ge4$. If $m=3$ and $x<3$, eliminate a free slot directly. For $m=x=3$ the invariant dimension of the top quotient itself is zero by the character calculation below. No injectivity assumption is needed in this exceptional sector.

Super-antisymmetrization and taking the indicated reductive invariants are exact. The surviving $t=3$ row carries the full conserving wave differential, including the trace from linear vector fields. To check its sign, put the three translations first and move each selected pair to the front with the super-exterior sign. A bracket of two other inputs moves back past three translations with sign $-1$. The contribution of a translation paired with the $i$th remaining input $X_v(p_i)$, summed over its three possible positions, is $(-1)^{i-1}p_i(v)$ times the symbol omitting that input. After extracting the common $-1$ this equals

$$
(-1)^{i-1}\!\!
\sum_{\substack{j\ne i\\\text{remaining input slots}}}p_j(v)
=-(-1)^{i-1}p_i(v).
$$

Indeed this is precisely transport by the omitted constant vector in the full wave formula. Evaluating the nonconstant vector slot as $(e^{p_i(z)}-1)v$ subtracts that transport and the trace restores it. Any term with two bare constant vector inputs vanishes because one remains undifferentiated or the two bracket to zero.

In total degrees $6,7,8$ one has $m\ge3$. After translation cohomology, only $(3,3),(4,3),(5,3)$ remain in these degrees, so no later differential can enter or leave total degree seven.

## Dimension and rank certificates

Let $o$ be the number of odd inputs. The determinant weight in momentum coordinates is $1+o/2$ from the translation volume and odd half-densities. Euler weight fixes total momentum degree $D=3+x+o/2$. In `character.py` the modes have the monomial's three weights shifted by the negative vector weight for $X$, no shift for $A$, and the covector weight for $O$. Matrices have spin weights $2,0,-2$, odd spinors $1,-1$. Take exterior powers in $X,A$ and symmetric powers in $O$, with positive jet degree in $X$. Alternating exterior powers of the three total momenta compute the Koszul quotient. The Weyl denominator selects the signed permutation shifts $1+o/2+\sigma(i)-i$ in the three tangent weights, and spin weight zero minus weight two.

Entries below increase first in $o=0,2,4$, then in $x=0,\ldots,m-o$.

| $m$ | $o=0$ | $o=2$ | $o=4$ | total |
|---|---|---|---|---|
|3|0,0,0,0|1,1| |2|
|4|1,0,4,0,6|6,14,19|7|57|
|5|0,2,3,13,0,12|10,56,90,104|40,86|416|

An independent four-input construction in `frame.py` fixes the momentum frame $P=(p_1,p_2,p_3)$, $p_4=-p_1-p_2-p_3$. With $\delta=\det P$ the whole tensor is its value in the identity frame on $P^{\mathsf T}v$, $A$, $P^{-1}\alpha\otimes u$, multiplied by $\delta^{1+o/2}$. This determines the polynomial on the dense locus $\delta\ne0$.

- Impose zero spin weight and the raising-generator equations. Adjacent same-species exchanges act on the arguments by changing the frame and contribute the determinant sign $(-1)^{1+o/2}$ in addition to the exterior sign for even species.
- At $o=0$ the determinant differentiates any chosen three momenta by conservation. If all four are vectors, choose the omitted momentum from any of the extra vector pairings.
- At $o=2$ both denominators cancel. For a vector first slot set $p_1=0$. The transformed vectors then have zero first coordinate and the two adjugate-transformed covectors lie along the first axis. These conditions cover generic $p_2,p_3$ and arbitrary allowed polarizations. Enforce vanishing there and use exchanges for the other vector slots. Eliminating an odd momentum leaves the vector ideals in independent variables.
- At $o=4$ one denominator $\delta$ remains. At rank two, $\operatorname{adj}P$ has one-dimensional image with arbitrary direction. Vanishing for four proportional covectors and each spin configuration gives divisibility by the irreducible determinant.

The resulting $1,021$ components give the same $57$ dimensions. For the incoming basis let $q,r$ be the odd momenta and use $\det(\alpha,q,r)\det(\beta,q,r)$ times $(q-r)(v)\epsilon(u,s)$ for $XOO$, and times $\epsilon(u,As)$ for $AOO$. The boundaries have rank two and vanish on even inputs.

For the even restriction let $T$ be the total tangent Jacobian, adding $v p^{\mathsf T}$ for each vector, and let $A$ be the total current. Then $c_2(E)=\det(A^{\mathsf T}-\tfrac12\operatorname{tr}(T)I)=\tfrac14\operatorname{tr}(T)^2-\tfrac12\operatorname{tr}(A^2)$. Use the coefficient of the product of all four input parameters in the polynomials

$$
16c_2(E)^2,\qquad
4\bigl(c_2(T)c_2(E)-c_1(T)c_3(T)\bigr)
$$

in the identity momentum frame. The determinant frame factor supplies the alternating sign away from the identity frame. The two restrictions have rank two. `jacobi.py` evaluates the $57$ columns at integer five-wave inputs. The $53$-row minor in `check.log` has determinant $695520\bmod 1000003$. The rank on the $46$ coefficients vanishing on even inputs is at least $44$. These are lower bounds from exact evaluations. The lifted columns set the two components $AAOO:(0,1,5,5)$ and $XXOO:(0,0,4,5)$ to zero, fixing the two boundary directions. Component numbers start at zero in the vector basis, matrix order raising, diagonal, lowering, and covector-major spin order.

`all.cpp` proves closure of all four columns independently of the sampled minor. Each five-input differential is polynomial of total degree $D$ by the displayed brackets. Fix the first three momenta to the coordinate covectors and set

$$
p_4=(1+3i,2+3j,3+3k)^{\mathsf T},
\qquad p_5=-(1,1,1)^{\mathsf T}-p_4,
\qquad i,j,k\ge0,\quad i+j+k\le D.
$$

Every four-input frame after merging a pair is invertible. Its determinant agrees up to sign with the minor of the three unmerged momenta, which is $1$, an entry of $p_4$ or $p_5$, or a difference of distinct entries of $p_4$. The grid is unisolvent by the triangular Newton basis of products of binomial polynomials. Spin weight eliminates the other components. The $357984$ component checks and $3294315$ nonzero-polarization substitutions give zero alternating sums in all four columns.

For integer bounds, each post-merge momentum is a vector with entries bounded by one plus $0$ or $\pm p_4$. Since $|(p_4)_i|\le27$ and repeated $p_4$ terms in minors vanish, cofactors are bounded by $2+4\cdot27=110$ and determinants by $6+18\cdot27=492$. The doubled bracket has polarization components bounded by $140$. At most one frame slot changes, giving the bound $3\cdot140\cdot110=46200$ on its transformed components. With at most twenty bracket outputs, the absolute accumulation for two or four odd slots is bounded by $20\cdot1296\cdot384\cdot46200\cdot110^3<2^{63}$. With no odd slots the bound is $20\cdot81\cdot384\cdot9408\cdot28^3\cdot492<2^{63}$, since the changed vector uses at most $3\cdot112\cdot28=9408$.

Thus the ranks are exactly $2,53$, and

$$
\dim H^7_{\rm cont}(E(3|6),\mathbb C)=57-53-2=2.
$$

The two displayed even restrictions distinguish the classes. The calculation fixes no theory-dependent anomaly coefficient.

## Independent comparison and replay

`compare.py` evaluates the supplied contraction words using the ordered polarizations of this audit. For `currents.txt` with SHA-256 `b924d413d43af54e81ef3f0173e1a76271363b7ba3093ac21b35ca4dc9aec10d`, its two integer columns on all $1021$ components equal the four columns of `frame.in` multiplied on the right by

$$
\begin{pmatrix}
3&0\\
0&3\\
12&3\\
-24&-6
\end{pmatrix}.
$$

The last two rows multiply the doubled differentials of $XOO,AOO$ in that order. The first two rows multiply the independent lifts specified above.

Python 3.14.3, python-flint 0.9.0, Apple Clang 17.0.0. Run from this directory with assertions enabled.

```sh
set -eo pipefail
c++ -std=c++17 -O3 -ftrapv -Wall -Wextra all.cpp -o audit
python -B character.py
python -B frame.py
python -B jacobi.py
./audit <frame.in
python -B compare.py ../currents.txt
```

Signed by Codex `m5_ward`, independent derivation and replay.
