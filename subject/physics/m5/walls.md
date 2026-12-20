# Wall relations and descent of the ordered periods

Use the [ordered periods and Miura tests](valleys.md), with $p=-c'$, $n=N-1$, $t=N/(N+M)$ and $a_i$ the affine labels of $\mu$. Write $r$ for the number of positive $a_i$ with $1\le i\le n$. The inputs are $p\mu$ at zero and $p\theta$ at one, the diagonal output is $p\mu$. Put
$$
 b_i=p\mu^i-d(N-i),\qquad
 b_i-b_{i+1}=p a_i-d\quad(1\le i\le n),\qquad b_N-b_1=p a_0-d .
$$
The last equality uses $pM=dN$.

Take the [universal Ward space](bound.md) with the indicated moving module at one and Verma modules on the other two legs. We use its upper bound $n$ and the map from the moving module to the cyclic Fock image. We also use the injection of simple intertwiners by pullback. Only the level-one relations on the other legs will be needed to pass from this bound to the diagonal simple multiplicity.

## Continuing the auxiliary rows

At a wall $a_i=0$, keep chamber $i$ as an auxiliary functional on the universal Ward space. First take all finite labels as complex parameters near the given point, allowing nonintegral charges and keeping the input at one fixed. Evaluate on fixed mode words on all three Verma tops, with the moving leg projected as in the universal calculation. Fock representatives and mode coefficients depend holomorphically on the charges. The [continuation coordinates](valleys.md#ward-identities-and-continuation) leave only one possible polar divisor through the given point in chamber $i$, namely $a_i=0$. Its possible simple pole comes from the lone face $u_i=0$. Every joint face has a nonzero gap count or a nonzero multiple of $t$ as in the chamber argument.

The coefficient of this pole is $-1/t$ times the continued integral over the other positions of the coefficient of $u_i^{-1}$ at $a_i=0$, with those positions fixed. To see the fixed-position assertion even for higher descendant poles, first take $\operatorname{Re}t$ sufficiently negative and the other labels positive. Factor out the largest required inverse power of $u_i$ from the rational contractions. The remaining integral in the other coordinates may be differentiated in $u_i$ through the required Taylor order at zero. Indeed extend the integrand by zero across each moving lower endpoint of an arm. Its adjacent gap has enough positive power for all those derivatives and all other endpoints are integrable. There are no moving-boundary terms. Taylor integration in $u_i$ now gives the residue formula, which extends meromorphically in the other parameters.

At $a_i=0$ this coefficient inserts the screening zero mode on the incoming state. Its action on the top is zero because the charged power is $u_i^0$ with no pole. It commutes with every Miura mode by [screening](screening.md), since the powers in this pair of Fock modules are integral. It kills all incoming descendants of the top. Hence the possible residue vanishes and the chamber has a holomorphic continuation on every fixed mode word. Ward identities and moving-leg relations continue as equalities. This argument applies separately to each vanishing label at an intersection. It does not state that the continued row factors through the simple incoming module.

## Independent finite-wall relations

Write $J_{f,-1}$ for the creation operator with traceless sheet coefficients $f$, paired by the brane metric. For the incoming modes $U_{s,-1}$ read the coefficient of $z^{m-N+1}$ in the Miura product applied to $z^m$. The first creator at sheet $i$ multiplies
$$
 P_i^+(w)=
 \prod_{\substack{j<i\\\mathrm{earlier\ sheets}}}(w+b_j+d)
 \prod_{\substack{j>i\\\mathrm{later\ sheets}}}(w+b_j),\qquad w=dm .
$$
The first power correction here raises the exponent acted on by each earlier derivative. The simple-root projections are the adjacent differences
$$
 P_i^+(w)-P_{i+1}^+(w)=-p a_i R_i(w),\qquad
 R_i(w)=
 \prod_{\substack{j<i\\\mathrm{earlier\ sheets}}}(w+b_j+d)
 \prod_{\substack{j>i+1\\\mathrm{later\ sheets}}}(w+b_j) .
$$
In descending monic degrees $n-1,\ldots,0$ the determinant of $R_1,\ldots,R_n$ is
$$
 \prod_{\substack{1\le j<m\le n\\\mathrm{index\ pairs}}}
 (b_j+d-b_{m+1})
 =
 \prod_{\substack{1\le j<m\le n\\\mathrm{index\ pairs}}}
 \big(p(a_j+\cdots+a_m)-d(m-j)\big).
$$
Indeed evaluate at $-b_{m+1}$ and cancel the Vandermonde as in the outgoing calculation. No factor vanishes since $N$ cannot divide $m-j$ in this range. The monic falling factorials of the differential operator give the same determinant.

Consequently for each $i$ there is a holomorphic linear combination of the incoming $U_{s,-1}$ whose Fock image on the top is exactly
$$
 a_i J_{\omega_i,-1}|p\mu\rangle,\qquad
 \langle\omega_i,\alpha_j\rangle=\delta_{ij}.
$$
Here $\omega_i$ is the fundamental weight and $\delta_{ij}$ records equality of simple-root labels. The combination is obtained by inverting the matrix with columns $-pR_i$, without dividing by $a_i$. At $a_i=0$ its image vanishes and it is a relation on the simple highest-weight module. Denote evaluation on this vector and the two unchanged tops by $L_i$.

At generic parameters its insertion multiplies the density by
$$
 p a_i(1/u_i-1).
$$
The first term is the screening at $u_i$ contracted with $J_{\omega_i,-1}$ at zero and the second is the contraction with the field at one, since $\langle\omega_i,\theta\rangle=1$. In chamber $k\ne i$ no $1/a_i$ pole occurs. Even when $a_k=0$ the multiplier has no lone $u_k^{-1}$ term. The continued value there is zero on $a_i=0$.

In chamber $i$ the simple pole of the moment with $1/u_i$ instead cancels $a_i$. At $u_i=0$ the two arms separate. The incident gap on each existing arm adds $-t$ to its near-zero endpoint power. Hence, writing $\mathcal C_k$ for the continued chamber functional and using the interval weights $X_{ij}$ of the ordered periods,
$$
 L_i(\mathcal C_k)=
 -\delta_{ik}\frac p t
 \prod_{\substack{1\le m<i\\\mathrm{left\ chain}}}
 \mathrm B(X_{m,i-1}-t,1-t)
 \prod_{\substack{i<m\le n\\\mathrm{right\ chain}}}
 \mathrm B(X_{i+1,m}-t,1-t)
 \qquad(a_i=0).
$$
This follows also by taking the coefficient of $1/a_i$ before multiplying by $p a_i$. Every nonempty interval in these products has length $l\le N-2$. Its first argument is $l-t(\sum a_j+l)$ with the sum over that interval. The multiplier of $t$ lies between one and $M+N-2$, and adding one for the sum of beta arguments still leaves it below $M+N$. Thus every diagonal entry is nonzero, including when one or both products are empty.

## The affine relation and the full rank of the outgoing tests

For the transmitted modes let $Z_s$ denote the $U_{s,1}$ top test, $2\le s\le N$. When $a_0>0$ their matrix on all $n$ chambers is invertible, including the just-continued rows. Indeed these tests use polynomial first moments, so their values are exactly the full determinant of [the outgoing calculation](valleys.md#testing-with-the-miura-modes). Thus the universal bound is attained and the $Z_s$ give coordinates on the universal space.

The same coordinate assertion holds at $a_0=0$. Cyclically permute the affine labels so a positive entry is in position zero. The $N$ numbers $b_i$ are then cyclically permuted, since their consecutive differences, including the last, are permuted and their sum is fixed. They are the shifted Miura roots in tensor units and determine the Verma highest character by their unordered indicial polynomial. Equivalently $b_i/d=\beta_i-N+i$ in the [ground polynomial](zhu.md#the-finite-polynomial-equations). The two external Verma characters and the universal Ward problem are unchanged. The rotated charges need not be neutral segment configurations. They are used only to compute the same universal test map, for which the continuation and determinant required nonnegative integer labels but no root-lattice condition.

At $a_0=0$, $b_1-d=b_N$. Every polynomial $P_i(w)$ in the outgoing calculation has the factor $w+b_N$. Therefore the linear combination of outgoing tests
$$
 L_0=\sum_{\substack{2\le s\le N\\\mathrm{Miura\ modes}}}
       \left(\prod_{\substack{0\le j<N-s\\\mathrm{falling\ factors}}}
           (-b_N-jd)\right) Z_s
$$
vanishes on the Fock output at level one. Indeed the polynomial computation used arbitrary traceless first current coefficients, since the adjacent-gap coordinates span that space. These coefficients are realized by the level-one oscillators via their nondegenerate projected pairing. In particular it vanishes on the cyclic output and descends as a necessary relation on the simple quotient, where the top line is unchanged. Its coefficient of $Z_N$ is one, so it is nonzero on the universal space by the coordinate assertion.

For every chamber, including all the auxiliary ones, $L_0(\mathcal C_k)=0$ at the affine wall. This follows directly from the regular polynomial moments, or by continuing within $a_0=0$ from generic finite labels on that wall. The finite-wall diagonal test matrix above thus proves independence of $L_0$ from every imposed $L_i$ with $i\ge1$.

## Descent

The dimension after these necessary conditions is at most
$$
 n-(n-r)-[a_0=0]=r-[a_0=0].
$$
The simple intertwiner space already has this dimension by [fusion](fusion.md#a-segment-on-every-adjacent-pair). Thus every functional satisfying these conditions descends through the full simple quotients. The chambers with positive terminal label satisfy them and attain the dimension by the outgoing rank bound. The auxiliary rows with $a_i=0$ instead fail the indicated finite-wall relation and are discarded.

Run `python3 -IB valleys.py | cmp - valleys.log` for the incoming and outgoing determinant tests and the wall checks.

Independent calculation by Codex `bulk_four`.
