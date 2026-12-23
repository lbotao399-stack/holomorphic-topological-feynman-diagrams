# Dimension of the full three-plane restriction

For the [three-plane restriction](README.md) use $G=\mathrm{Gr}(3,V)$ with tautological subbundle $S$ and quotient $V/S$. The variable two-form $k\wedge u$ is in $\det(V/S)^*$. Its square supplies the coefficient line
$$
 L=\det(V/S)^2=(\det V)^2(\det S^*)^2 .
$$
At fixed excess $a\ge1$, put $H_a=\operatorname{Sym}^a V$. The coefficient bundle for one wave with $X\in S$ is
$$
 0\longrightarrow H_a \xrightarrow{\ q(X)\ } H_{a+1}\otimes S^*
        \longrightarrow J_a\longrightarrow0.
$$
Fibrewise $q(X)$ is an irreducible bilinear polynomial and generates the ideal of the transverse pairs. Thus a list with $m_a$ occurrences of each excess gives the multiplicity of $(\det V)^4$ in
$$
 H^0\left(G,L\otimes\bigotimes_{a\in\mathrm{excesses}}\Lambda^{m_a}J_a\right).
$$

This counts precisely the restrictions of full symbols. Resolve each exterior quotient by terms
$\operatorname{Sym}^r H_a\otimes\Lambda^{m_a-r}(H_{a+1}\otimes S^*)$ in resolution degree $r$. All terms in the tensor product, after twisting by $L$, are acyclic in positive degree. Indeed the variable factors split into $\mathbb S_\lambda S^*\otimes(\det S^*)^2$ with at most three rows. By Borel–Weil their sections are $\mathbb S_{\lambda+(2,2,2)}V^*$, with no higher cohomology. Thus the resolved bundle also has no higher cohomology and the zeroth resolution term surjects on sections. Moreover, the map from full polynomial coefficients to sections of that term is onto. Before alternating the slots, on each Schur component it is the Cartan product
$$
  \mathbb S_{(2,2,2)}V^*\otimes\mathbb S_\lambda V^*
       \longrightarrow \mathbb S_{\lambda+(2,2,2)}V^* .
$$
Highest vectors restrict nontrivially on the coordinate three-plane. The twist by $(\det V)^2$ converts the first factor into the required $\mathbb S_{(2,2)}V$. The projections to alternating slots and determinant weight are exact, and the full relations $q(X)=0$ already vanish on restriction.

For an independent character calculation use diagonal characters $x_1,\ldots,x_5$ on $V$ and the coordinate plane $I=\{1,2,3\}$. At this point the jet character is
$$
 J_a(x)=H_{a+1}(x)\sum_{\substack{i\in I\\\mathrm{weights}}}x_i^{-1}-H_a(x).
$$
Let $E_{h,w}(x)$ be the coefficient at length $h$ and excess $w$ of the exterior algebra on these jet characters. The dimension is the constant term
$$
 \frac{1}{3!2!}\operatorname{CT}
 \left[
    \left(\prod_{i=1}^5x_i\right)^{-2}
    \left(\prod_{i\in I}x_i\right)^{-2} E_{h,16}(x)
    \prod_{\substack{i\ne j\\ i\notin I\ \mathrm{or}\ j\in I}} (1-x_i/x_j)
 \right].
$$
Indeed the Grassmannian fixed point formula divides by $\prod_{i\in I,j\notin I}(1-x_i/x_j)$ from the cotangent weights. This cancels those factors of the Weyl product. The ten choices of $I$ contribute equally after taking the constant term. Equivalently the fixed point identity follows by expanding the five-variable Schur numerator for $\mathbb S_{\lambda+(2,2,2)} V^*$ in its first three rows.

Use the order-nineteen grid with product one. Each resulting Laurent monomial has total exponent zero and every exponent is at least $-h-2-2-4\ge-17$. A surviving exponent list is constant modulo nineteen, hence zero modulo nineteen by the total degree, and therefore identically zero. Label the torus by powers of a primitive root with the five labels summing to zero modulo nineteen. Repeated labels make the remaining Weyl factor zero. Sort the first three and last two separately to absorb $3!2!$. There are $6120$ label lists. At each list compute the exterior character by Newton's identity in the integral cyclic group ring
$$
 hE_{h,w}(x)=
 \sum_{\substack{1\le k\le h,\ a\ge1,\ ka\le w\\\mathrm{Adams\ powers\ and\ excesses}}}
 (-1)^{k-1}J_a(x^k) E_{h-k,w-ka}(x).
$$
The two determinant factors reduce to the second alone. In the sum over lists the nonzero residues have equal coefficient by rescaling. All coefficients add to zero at the identity because of the Weyl factor. Evaluation at a primitive root thus multiplies the zero-residue coefficient by $19/18$. Dividing by the torus order $19^4$ gives the normalization $18\cdot19^3$ in the denominator.

The [integral character calculation](threechar.cpp) gives the [dimensions](threechar.log) at five through nine slots
$$
            114,\qquad 3663,\qquad 35715,\qquad 155542,\qquad 358691.
$$
The largest unweighted exterior dimension in these ranges through excess sixteen is $634496981120730$, obtained by using $\dim J_a=3\binom{a+5}{4}-\binom{a+4}{4}$ in the exterior algebra. In Newton's sum there are fewer than $9\cdot16$ terms with $\dim J_a\le13110$. The final summation has at most $6120$ lists and the Weyl factor has coefficient norm at most $2^{14}$. Both bounds fit in signed 128-bit integers.

The character calculation and independent polynomial checks are due to `mt_orbit_review`.
