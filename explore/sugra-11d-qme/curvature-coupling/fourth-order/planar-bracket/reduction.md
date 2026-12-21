# Planar reduction at every even loop order

Use the [planar inputs](README.md#normal-polarizations-and-the-ward-sign). Write $T$ for three ordered planar vectors and one unit planar form, $H$ for a planar vector followed by three normal potentials of ordered determinant one. Put $s=\lambda g$, $V=(\operatorname{tr}M^3)^2$ and let $F$ be the binary multiplier. For classical vertices alone take $F(x)=x$.

At $n=2r$ loops retain connected graphs with $2n-2$ trivalent vertices and four bivalent vertices, each carrying one hard input. At tree level use one edge and two hard inputs on each vertex. Use the [positive cycle orientation](../../../../../code/htk/CONVENTIONS.md) and let $D_\Gamma$ be the unnormalized projective density for two holomorphic directions and one topological direction. Choose any local order of the three flags at each vertex, including the hard flags. Let $P$ be the permutation sign taking the concatenated list to edge pairs in tail-head order followed by hard flags in label order. With $z_v$ the determinant of the first two incoming momenta at vertex $v$, the contribution to $T$ is
$$
 \boxed{\displaystyle
 \left(\frac{384 V s^3}{\pi}\right)^r
 \frac{P}{|\operatorname{Aut}\Gamma|}
 \int D_\Gamma(t)\prod_{v\in\Gamma}F(z_v)\,dt .} \tag{1}
$$
The integral denotes the positive projective integral. Sum over labelled hard inputs with label-preserving automorphisms, or sum over their assignments before dividing by the unlabelled symmetry. The result on $H$ is $-g$ times (1).

For higher vertices (1) assumes the positive Euler derivative bounds and constant-form Ward identities used in the [binary restriction](README.md#closure-on-these-fields) at the orders being inserted. The formula concerns the unrooted contact. It makes no existence assertion for unrestricted higher vertices.

## Removing the normal insertions

A positive-loop graph starts with $6n+1$ edges and $5n+2$ vertices. For classical cubics the $3n$ ordinary normal jets occur at distinct bivalent vertices. Their field strengths are $q_j\wedge a_j=\iota_{v_j}\omega$. Contract each such vertex into an edge, retaining the order of the marks along it. This leaves $3n+1$ edges and $2n+2$ vertices.

Let $B$ be the incidence matrix with signs tail minus head, deleting the root column, $C$ the cycle matrix, $L=C\operatorname{diag}(t)C^{\mathsf T}$ and $U=\det L$. On an edge $e$ with $k$ marks give the successive pieces times
$$
 t_e(1-u_1),\ t_e(u_1-u_2),\ldots,\ t_e u_k,
 \qquad 1>u_1>\cdots>u_k>0.
$$
Keep the first piece in the old position, appending all further pieces in mark order. The [split-time calculation](../subdivision.md#splitting-the-schwinger-time) leaves $L$ unchanged. Kirchhoff gives outgoing minus incoming current $q_j$ at mark $j$. Thus the column for $du_j$ is $t_e C_{\cdot e}\otimes q_j$. The orientation is positive in old times followed by mark coordinates. Each mark already supplied one power of $q_j$ through its field strength. Extracting the second power leaves every other current planar after using local conservation at the mark. In coordinate-major row order the normal determinant is
$$
 \det\big(q_j\otimes C_{\cdot e_j}\big)_{j=1}^{3n}
 \prod_{j=1}^{3n}t_{e_j}. \tag{2}
$$
Here the parenthesized expressions are columns. All $3n$ normal rows follow the two planar blocks and the real Pfaffian comes first.

For vertices of orders $j>0$ there are $2j$ additional normal slots per order-$j$ vertex in the total input count. At any such vertex eliminate one internal momentum first. Each external normal jet uses both its momentum powers there, so it cannot supply a row of (2). Exactly $3n$ classical bivalent normal insertions are still necessary. Fewer leave a missing normal row and more give dependent columns. After deleting these insertions and ignoring the normal slots on the remaining vertices, the average number of flags per vertex is three. No vertex has fewer than two internal flags. A remaining vertex with only two flags has no source and its split column is zero. Thus every vertex has three remaining flags, with exactly $2j$ normal slots at order $j$. The symmetric Taylor coefficient on these slots includes $1/(2j)!$. The [normal Ward calculation](README.md#normal-polarizations-and-the-ward-sign) gives the classical polarization tensor times the order-$j$ multiplier in $F$ in place of the classical area. This includes arbitrary internal planar polarizations by the same calculation on the three flags. Every internal vector is paired with the potential Euler derivative at the opposite flag. This derivative is transverse by exact-shift invariance, so the [replacement inside contractions](fifth.md#the-three-remaining-flags) is valid. If a planar edge current is identically zero, its potential end kills the contribution. A positive vertex differentiates this flag, using the conserved determinant in the case of $J$. At a classical three-potential vertex the two remaining momenta are opposite, and at an ordinary normal mark the mixed volume in the computation below contains the planar current. The reduced vertex on such a current has $F(0)=0$ as well.

## Spinor contraction

First put $g=1$. Identify the planar vector, normal potential, normal vector and planar form with $1,\alpha,\iota_t\omega,h\omega$. Use three auxiliary odd variables $\theta$ in the ordered normal frame. The field coefficient $A_I$ of a sorted exterior basis monomial $\theta^I$ has parity $1+|I|$. Encode the field by the odd polynomial
$$
 A(\theta)=\sum_{\substack{I\subseteq\{1,2,3\}\\\mathrm{exterior\ basis}}}
 (-1)^{\binom{|I|}{2}}A_I\theta^I.
$$
Write $[\theta^{123}]$ for extracting the top monomial on the right. At a three-flag vertex the tensor is
$$
 -F(z_v)[\theta^{123}]A_1 A_2 A_3 .
$$
Indeed the sign on ordered coefficients of degrees $d_1+d_2+d_3=3$ is $(-1)^{d_2}$ times the ordered exterior evaluation. For two opposite momenta $p,-p$, the planar vector $u_p$ pairs to $+1$ with a planar potential $\ell$ satisfying $[-p,\ell]=1$. Normal vectors pair canonically with normal potentials. Consequently the odd edge derivative on the ordered pair $A_s A_t$ gives
$$
 -\prod_{i=1}^3(\theta_t^i-\theta_s^i).
$$
The scalar and top terms are $-\theta_t^{123}+\theta_s^{123}$. The six other terms pair each degree-one basis element with its complementary two-form.

At a mark take the left flag incoming with momentum $p$, and the right flag with momentum $-p$ after extracting the normal field strength. The [two bare cubics](../../../collaboration/gamma_ward.md#the-two-possible-vertices) give
$$
 B_v(t,t')=\omega(v,t,t'),\qquad
 B_v(\alpha,h)=B_v(h,\alpha)=h\alpha(v).
$$
For the second identity use the outgoing momentum $-p-q$ before extracting $q\wedge a=\iota_v\omega$. In particular $\det(\ell_p,\alpha,a,p,q)=\alpha(v)$ when $[p,\ell_p]=1$. In the auxiliary variables both tensors are
$$
 -[\theta^{123}]\,(\iota_v A_{\mathrm{left}})A_{\mathrm{right}} .
$$

## The second determinant and its sign

Order the original vertices first and then the $N=3n$ marks, with the left flag before the right flag. Pairing all flags before the four external flags still has sign $P$. Each insertion adds a consecutive pair between the two old ends in the target list, and reordering whole pairs is even. The $5n+2$ vertex minus signs multiply to one. Each vertex expression before top extraction is odd with even top coefficient, so all top monomials may be extracted together in vertex order.

Temporarily distinguish the auxiliary variables of the two flags at each mark. Put the $N$ left contractions in mark order, acting rightmost first. Each passes all original three-flag vertices and the earlier undifferentiated pairs, an even number of odd factors. They pass the edge derivatives together with sign $+1$ since $N$ is even. The rightmost edge acts first, crossing only undifferentiated pairs. The edge signs give $(-1)^{6n+1}$. Moving the ordered external coefficients in front of the edge products gives the same sign, since their total parity is odd. On $H$ the remaining external factor is the product of three odd coordinates at the three potential vertices. On $T$ it is minus the top monomial at the form vertex.

Let $\widetilde B$ be incidence after subdivision. Replace the difference $\theta_{\rm head}-\theta_{\rm tail}$ at the incoming edge of mark $j$ by that difference plus $\eta_j v_j$, with $\eta_j$ odd. Extracting $\eta_1\cdots\eta_N$ reverses the left contractions, giving the correction $(-1)^{\binom N2}$. Subtract the root variables from all other vertex variables. The edge products contain no root variable, so all three root coordinates must come from the external factor. Choose the last original vertex as root. Moving it past the marks gives even sign. The residual top coefficient is a determinant with edge-major rows and vertex-major columns,
$$
 \det\big[-\widetilde B\otimes 1_3,\ Y\big],
$$
where column $j$ of $Y$ is $v_j$ supported on the piece arriving at mark $j$. Moving the $N$ auxiliary columns past the root variables has even sign.

Repeat the old cycle columns along the pieces to obtain $\widetilde C$. Its positive orientation is unchanged. Indeed add each set of further piece rows to its first piece row in incidence, leaving the old incidence and an upper triangular block with diagonal $+1$ on mark columns. A right inverse of $C$ on the old rows extends by zero on the new rows. Moving its $n$ columns across mark columns has even sign. The [unimodular tree and cycle decomposition](../../../../../subject/foundations/bv/heat/README.md#sign-without-enumerating-cotrees) then gives
$$
 \det\big[-\widetilde B\otimes 1_3,\ Y\big]
 =(-1)^{3(5n+1)}\det\big((\widetilde C\otimes1_3)Y\big).
$$
The last rows are cycle-major. Reordering them to coordinate-major gives $(-1)^{3\binom n2}$, cancelling $(-1)^{\binom{3n}2}$. The surviving sign from negative incidence is minus. Thus the $H$ numerator is
$$
 -P\prod_{v\in\Gamma}F(z_v)\,
 \det\big(v_j\otimes C_{\cdot e_j}\big)_{j=1}^{3n}, \tag{3}
$$
and $T$ has the opposite sign. This calculation permits adjacent marks on an edge and forces zero if their normal vectors are dependent.

## Summing placements

The ordered simplex on edge $e$ has volume $1/k_e!$. Permuting its $k_e$ labelled marks changes the signs of (2) and (3) together. The $k_e!$ orders cancel that volume. Orbit-stabilizer gives the symmetry denominator of the reduced graph when all placements are summed. A reduced self-edge is harmless, since its planar current vanishes and its adjacent area is zero.

One may include all placements in this sum. If the reduced graph violates the kernel sparsity condition, a subgraph on $b$ independent circuits with at most $3b$ edges gives a zero kernel. Its $3b$ rows are supported on those edges and horizontal under scaling their times. This follows also by expanding the real Pfaffian in Gaussian current rows as in the [kernel conventions](../../../../../code/htk/CONVENTIONS.md). Conversely on an admissible reduced subgraph of $b$ circuits the mark columns in (2) must span the three normal copies of those circuits. Choose the circuit basis starting with these $b$. Only marks on the subgraph can supply those $3b$ rows. A nonzero term therefore has at least $3b$ extra edges there, reaching the required $6b+1$. For a general subdivided edge subset first discard edges outside its circuits. Each circuit uses whole chains of subdivided edges. Thus excluding inadmissible terms before summation makes no difference.

Expand $M$ as a sum of rank-one traceless matrices $v_i\otimes q_i$. Such matrices span by the [normal polarization argument](../../third-order/constant-forms/planar-nine/#six-transverse-waves-and-four-planar-labels). In the Taylor coefficient divided by $N!$, summing the product of the two determinants over all ordered lists of pairs $(i,e)$ gives Cauchy–Binet,
$$
 \det\left(
 \sum_{\substack{i,e\\\mathrm{summands\ and\ edges}}}
 t_e(v_i\otimes C_{\cdot e})(q_i\otimes C_{\cdot e})^{\mathsf T}
 \right)
 =\det(M\otimes L)=(\det M)^n U^3.
$$
The transpose here denotes the row of covector components and the cycle row. The $U^3$ replaces $U^{-5}$ by $U^{-2}$ and preserves the entire real Pfaffian. This proves the scalar kernel reduction before the remaining projective integrations.

## Couplings and tree normalization

For classical vertices the $H$ test has $3n+3$ external potentials and $6n+1$ internal potential ends. Subtracting one per vertex leaves $4n+2$ potential flags, hence $2n+1$ three-potential vertices. On $T$ there are two fewer potential flags, giving $g^{2n}$. Higher three-flag tensors include their additional coupling powers in $F$. By the [physical heat formula](../../../../../subject/foundations/bv/heat/README.md#gaussian-moments-and-the-coefficient) the coefficient on $T$ multiplying the ordered scalar numerator $P\prod F(z_v)$ and the unnormalized kernel is
$$
 \left(\frac{\hbar g^2\det M}{64\pi^{11/2}}\right)^n
 =\left(\frac{384 V s^3}{\pi}\right)^r,
 \qquad
 s^3=\frac{g^4\hbar^2}{1024\cdot24^3\pi^{10}},
 \qquad 3\det M=\operatorname{tr}M^3.
$$
At tree level use ordered flags $(0,1,e),(e,2,3)$ with $e$ forward. Then $P=+1$, the oriented empty cycle kernel gives $+1$ and the channel is $F([01])F([12]-[20])$.

For comparison, the ordinary five-dimensional scalar Chern–Simons convention uses odd letters, giving shuffle $P$. On the test with one top form the odd heat kernel crosses three odd coefficients and all other propagators are even. The coefficient is therefore $-(-1)^r(\hbar_5/(8\pi^{5/2}))^n$, with tree coefficient $-1$. Dividing by that tree sign, (1) is precisely the substitution
$$
 \hbar_5^2=-\frac{g^4(\det M)^2\hbar^2}{64\pi^6}.
$$

## A four-loop point

[The replay](reduction.py) uses a triangular prism with four edges subdivided once, all times one, and planar momenta $(1,0),(0,1),(2,3),(-3,-4)$. In the graph order given there $U=297$. Before automorphism division and with $F(x)=x$, the sum over all 24 assignments is
$$
 \sqrt{297}\sum_{\substack{\mathrm{hard\ assignments}}}
 P D_\Gamma(1)\prod_{v\in\Gamma}z_v
 =-\frac{11161887531394304881280}{1880947621600498003943077291928313}.
$$
Thus the spinor sum and hard alternation do not force pointwise vanishing at four loops. The [integrated calculation](projections.md) proves nonvanishing of two full sums by an independent argument.

The replay also checks (3) by explicit left derivatives on 240 assignments at two, four and six loops. For each normal coordinate choose a cotree of marked edges. Its complementary tree has one root carrying that external coordinate. Each edge of the tree must supply the coordinate at its child end, so the state assignment is unique. The test varies all three trees, the hard order, local flag orders, edge orientations and successive mark orders.

~~~sh
PYTHONPATH=../../../../../code python3 -B reduction.py | cmp - reduction.log
~~~
