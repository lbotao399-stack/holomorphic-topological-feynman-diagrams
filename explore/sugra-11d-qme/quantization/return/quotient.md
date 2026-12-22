# A common quotient at finite heat scale

Take $u=\hbar^2$ and the [same calibration and degrees](../scales.md#coefficients). On the flat minimal twist use the coefficient ring
$$
 \boxed{\displaystyle
 \frac{\mathbb C[g][[\lambda,\hbar]]}
 {\left(\lambda^3-gu/(14\,155\,776\pi^{10}),\
        g^5\lambda^2u,\ g^5u^2,\ g^2\lambda u^2\right)} .}
$$
Over this ring the [simultaneous primitives](README.md) give a local solution and compatible effective interactions at **every** positive heat scale. This includes the four-loop contact at $w=1,3,5$, arbitrary compact smooth exterior fields, the full free differential, the families over constant flat heat gauges, and the coherent residual Chevalley–Eilenberg (CE) action. We give the exact coefficient test also for graphs at positive scale, where odd loop counts must be retained.

This is a quotient in the couplings. Nothing is imposed on the field strength. In particular one cannot specialize $g$ to a nonzero number and still retain the four-loop coefficient, since then $g^5u^2=0$ would give $u^2=0$.

## All monomials and the carry

Start with $g^e\lambda^a\hbar^d$ before reducing the cubic. Write $a=3c+r$ with $0\le r\le2$. Its normal form before the three additional relations is
$$
 \frac{g^{e+c}\lambda^r\hbar^{d+2c}}
      {(14\,155\,776\pi^{10})^c}.
$$
Use $e,d$ in the following table for the exponents **after** this reduction. The entries are the allowed $g$ exponents, with a dash indicating no upper bound.

| $\hbar$ exponent $d$ | $r=0$ | $r=1$ | $r=2$ |
|---|---:|---:|---:|
| $0,1$ | — | — | — |
| $2,3$ | — | — | $0\ldots4$ |
| $4,5$ | $0\ldots4$ | $0,1$ | $0,1$ |
| $\ge6$ | $0,1,2$ | $0,1$ | $0,1$ |

In fact the calibrated ring is free on $1,\lambda,\lambda^2$ over $\mathbb C[g][[\hbar]]$ by homogeneous division by the monic relation. Test a generator $g^b\lambda^i\hbar^j$, $i\le2$, against a target $g^e\lambda^r\hbar^d$. The minimum carry is $s=0$ if $r\ge i$ and $s=1$ otherwise. The target is a multiple precisely when
$$
 e\ge b+s,\qquad d\ge j+2s .
$$
Sufficiency uses the extra $\lambda$ exponent $r-i+3s$ and multiplication by the scalar $(14\,155\,776\pi^{10})^s$. Further carries only increase the requirements. Products of monomials reduce to individual scalar multiples of monomials, so their span gives the entire ideal coefficientwise. In particular the last row in column zero uses $g^3u^3=(14\,155\,776\pi^{10})\lambda^2(g^2\lambda u^2)$. The ring still contains $\hbar^d$ for arbitrarily large $d$.

## Why the local equation is complete here

Use the local input including $D=\int\beta\,\mathrm{div}\,\mu$ in the [potential theory](../fourth.md),
$$
 A=I+\lambda J+\lambda^2K-uB-\lambda u C
       -\lambda^2u C^{(5)}-u^2 C^{(6)} .
$$
Use the common choice of $C$ and all available components of the last two terms in the [return calculation](README.md#coupling-and-full-density). Apart from the quadratic $D$, at curvature order $k$ and odd form count $w$ the coefficient of either an interaction or a local defect has monomial
$$
 g^{\lfloor k/3\rfloor+(w-1)/2}\lambda^{k\bmod3}u^{\lfloor k/3\rfloor}
$$
up to a numerical factor. This counts the potential slots before background substitution. The linear density differential preserves the count on the scalar-free subalgebra, where $\partial^2\beta=0$. Positive-loop local contacts have even loop count. An internal divergence at $D$ transfers to an exact shift and a univalent vertex cannot occur on a surviving positive-loop face. Equivalently use the [full free differential](../scales.md#restoring-the-full-free-differential) for this count. The first rows of the next table follow by the carry rule. In the last row $k=7,8$ have $r=1,2$ and $e\ge2$, while all $k\ge9$ have $e\ge3$ and $d\ge6$.

| $k$ | Surviving positive odd $w$ within the local arity |
|---|---|
| $0,1,2,3,4$ | all |
| $5$ | $1,3,5,7$ |
| $6$ | $1,3,5$ |
| $\ge7$ | none |

The kept equations are exactly the ones solved simultaneously. All omitted components vanish in the coefficient ring, including their insertions into higher equations. The three extra generators are the first omitted monomials at $(k,w)=(5,9),(6,7),(7,1)$. Hence this is the largest quotient, in the sense of the smallest additional ideal, that kills all the omitted monomials of the displayed physical grading. This maximality uses the grading alone and says nothing about whether individual omitted obstruction classes are zero.

For the four-loop part of the local equation the term is $u^2\mathcal O_4(I)$, with 22 vertices and 25 internal edges. If $s$ of the vertices are the three-potential cubic, the others have one potential each, including the density expansion. Thus $w=22+2s-25=2s-3$. The three surviving coefficients are
$$
 (s,w,g^s u^2)=(2,1,g^2u^2),\quad(3,3,g^3u^2),\quad(4,5,g^4u^2).
$$
None is zero in the quotient. The same coefficient must still include the tree and two-loop terms of $R_6$ in the [sixth equation](README.md#coefficients). Retention of the contact does not assert a nonzero value for its summed period on any particular test.

## Effective interactions and Ward identities

Use $A=D+V$, with $q=\{D,-\}$ in the unsmoothed pairing, $d'=d_{\mathbb R}+\bar\partial$, and let $d_{\rm par}$ differentiate the gauge parameters. For $L>0$ define $V[L]$ by the connected unmarked heat expansion of $V$ from time zero to $L$. Take a smooth simplex of constant positive Hermitian metrics and constant positive real diffusivities, with the volume fixed. The [closed family of heat forms](../scales.md#a-closed-family-of-heat-forms) gives $\Delta_L$ and its BV bracket $\{-,-\}_L$.

One must use the **connected graph formulas** in this quotient. A graph with $\ell$ loops has the nonnegative factor $\hbar^\ell$ after the connected expansion. Division by $\hbar$ in an exponential formula is only notation for these universal graph operations before reduction. Indeed $\hbar$ is a zero divisor here. Fixed arity and fixed degree give finitely many graphs by the [component bound](../scales.md#coefficients), including with parameter forms, quadratic vertices and arbitrary density arities. Thus choosing representatives, applying the graph formulas and reducing is independent of the representatives. No cancellation of a common $\hbar$ factor in the quotient is needed.

Use the background $\alpha$ and CE differential $\delta$ of the [residual symmetry calculation](../residual.md#the-resulting-brackets-and-their-action), including its ternary operation. Write $T_\alpha$ for field substitution and $h$ for the linear Hamiltonian of $\delta\alpha$. The extended input is $A^\alpha=T_\alpha A-h=D+V^\alpha$. To see that the background construction applies without any extra choice at the new orders, the derivatives of a correction at $k\ge2$ number $7k+(w+1)/2$. An Euler derivative evaluated on the background has at most $3+2k$ ordinary polynomial inputs of degree at most two, since the density fluctuation vanishes there. Thus
$$
 7k+(w+1)/2\ \ge\ 7k+1\ >\ 6+4k .
$$
All such corrections to the background equation vanish. The [first curvature lift and central equation](../residual.md#the-curvature-insertion-and-the-central-equation) are used over $\mathbb C[g]$ **before** taking the quotient. The same lift therefore works even in the presence of $g$ torsion. Its scalar-potential correction occurs only in the linear term from $D$. The background equations cancel all linear terms against $h$, and the central ghost drops out on fluctuations. Higher vertices have no scalar potential. This argument uses no simultaneous constant-form Ward condition on the chosen $C$.

The identity $\delta(T_\alpha A)=\{h,T_\alpha A\}$ cancels the mixed tree bracket. A linear insertion has a bridge and contributes no positive-loop local contact. The remaining local equation is the translate of the one already proved. At each CE degree the polynomial position coefficients require only finitely many derivatives of the Fourier tests. The [collision-face proof](../scales.md#the-lower-heat-face-as-a-sum-of-collision-faces) gives the local residual with its full wedge and no parameter dependence on the collapsed component. Outer edges retain the complete external differential and momentum dependence. The [conjugation by the quadratic vertex](../scales.md#restoring-the-full-free-differential) then gives
$$
 (d'+q+\delta+d_{\rm par})V^\alpha[L]
 +\hbar\Delta_L V^\alpha[L]
 +\tfrac12\{V^\alpha[L],V^\alpha[L]\}_L=0 .
$$
At zero CE ghosts this is the equation for $V[L]$. All ghost coefficients give the coherent Ward identities. For $0<L<L'$ the connected expansion of $V^\alpha[L]$ using $P_{L,L'}$ equals $V^\alpha[L']$ by propagator addition and the positive-time extra-edge comparison. The same identity holds without the CE extension. Pullback along simplex maps commutes with these formulas, yielding BV homotopies along paths and the higher compatibilities over simplexes. The [center and radial tests](../residual.md#coherent-quantum-ward-identities) exclude vacuum and one-field terms. The construction is for flat heat gauges and arbitrary compact smooth fields.

## Exact selection at positive scale

For a graph of $V[L]$ or $V^\alpha[L]$, let $\ell$ be its loop count, $k_i$ the curvature orders of its local vertices, $w_i$ their form counts before background insertion, and $w$ the number of remaining potential flags. Count as $p$ the potential flags filled by the background and $y$ the vector slots using its term $4gY$. All other background entries of the higher vertices cost no coupling. For the ordinary action $p=y=0$. Put
$$
 K=\sum_i k_i,\qquad \epsilon=\ell\bmod2,\qquad
 k=K+3\lfloor\ell/2\rfloor,\qquad b=\lfloor k/3\rfloor .
$$
There are no internal density contractions in $V^\alpha$ since there is no scalar-potential vertex. Thus with $v$ vertices,
$$
 \sum_i w_i=w+p+v+\ell-1 .
$$
The normal coefficient is, up to its numerical and graph factors,
$$
 g^{b+(w+p+\epsilon-1)/2+y}\lambda^{k\bmod3}\hbar^{2b+\epsilon}.
$$
In detail the carry is $c=\lfloor\sum_i(k_i\bmod3)/3\rfloor$. It contributes $(14\,155\,776\pi^{10})^{-c}$ and adds $c$ to both the $g$ and $u$ exponents. The coupling exponent becomes
$$
 \sum_i\lfloor k_i/3\rfloor+c+
 \tfrac12\sum_i(w_i-1)+y
 =\lfloor K/3\rfloor+(w+p+\ell-1)/2+y.
$$
Since $w+p+\epsilon$ is positive odd, the following is the exact test for the coefficient monomial. It makes no assumption on additional graph cancellations.

| $k$ | Condition |
|---|---|
| $0$ through $4$ | unrestricted |
| $5$ | $w+p+\epsilon+2y\le7$ |
| $6$ | $w+p+\epsilon+2y\le5$ |
| $\ge7$ | always discarded |

Equivalently the possible loop counts at fixed $k$ are $0,1$ for $k<3$, $0,1,2,3$ for $3\le k<6$ and $0,1,2,3,4,5$ for $k=6$, with $K=k-3\lfloor\ell/2\rfloor$ and the indicated field and coupling test. In particular one cannot discard the five-loop terms on parity grounds in this expansion. For $\ell=5$ they have $K=0$ and $w+p+2y\le4$. All terms have degree $2k+3\epsilon\le15$, although the coefficient ring itself has no such degree bound. If $D$ is retained as a vertex, add the number of surviving scalar-potential flags to $w$ in the test. Indeed with $a$ quadratic vertices and $t$ scalar-density contractions, $a-t$ scalar-potential flags survive and $v+a+\ell-1-t$ edges consume potentials, for $v$ other vertices. This gives the same count. In particular restoring the full free differential cannot uncover a discarded term.

## A converse at a single scale

For the local inputs under discussion the positive-scale master equation at **one** scale on all smooth compact tests is also sufficient to detect vanishing of the full local residual. This holds over the calibrated ring itself, over any homogeneous coefficient quotient, or over a separated quotient with the induced degree filtration and convergent formal expansions. The assertion concerns actions obtained from local inputs by the indicated heat expansion. It makes no reconstruction claim for arbitrary nonlocal solutions.

Here is the argument including a possibly nonzero local residual. Use $U_L$ for connected propagation from zero and $\mathcal R(A)$ for the local master residual including the coefficient differential when present. Before setting that residual to zero the [marked-face identity](../scales.md#master-equation-and-changes-of-scale) reads
$$
 (d'+d_{\rm par}+\delta)U_L(A)+\hbar\Delta_L U_L(A)
 +\tfrac12\{U_L(A),U_L(A)\}_L
 = U'_L(A)\mathcal R(A).
$$
The derivative on the right propagates one distinguished insertion, with the same coefficient for the no-edge graph as the insertion itself. This follows directly by choosing the collapsed vertices among the labelled input vertices, and includes the unsmoothed tree bracket. For a non-CE input omit $\delta$. The same identity holds with the CE-extended input. The conjugation formula, differentiated in any inserted interaction $S$, gives
$$
 U'_L(D+V)S=e^{T_{0,L}}U'_L(V)S,\qquad
 T_{0,L}=[\partial_{P_{0,L}},D].
$$
The first factor is invertible on each arity by the inverse exponential. It introduces no coupling denominators.

Order coefficients by filtration degree, then number of CE ghosts, then field arity. In $U'_L(V)S$ a graph with a loop raises degree by at least three. A tree with a positive-degree additional vertex increases degree, and a tree with a background vertex at degree zero and positive CE count increases the second index. In the remaining trees every additional vertex has valence at least three. With one insertion of arity $a$ such a tree has arity
$$
 a+\sum_{\rm additional\ vertices}(\text{valence}-2).
$$
Thus every nonempty such tree increases the last index. The argument includes the CE input after removing $D$ and the cancelled linear terms. At any first nonzero triple for $S$, the corresponding coefficient of $U'_L(V)S$ equals that of $S$. More generally one recovers each coefficient recursively on the image by subtracting the already known lower triples. Tests separate local functionals modulo total derivatives. This proves injectivity at fixed $L$ without evolving a distribution backward by the heat operator.

The equation with the full free differential is equivalent to the displayed propagated equation by the same invertible conjugation. Consequently, for a proposed input, the necessary and sufficient test is that every surviving normal coefficient of its local residual vanish as a functional. To test existence within this class of inputs the coefficients of the counterterms must solve these equations simultaneously. A nonzero obstruction class cannot be removed just by changing scale. For a different quotient use reduction in that quotient. No independence of monomials is presumed for a nonmonomial relation.

Run `python3 quotient.py` in this directory to replay the carry tests, the graph counts and the insertion filtration.
