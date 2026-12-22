# Four quadratic insertions at three differentiated currents

Continue the [three-current polarization resolution](five.md). In each term the relative representative can be made **zero on four or more quadratics**. This removes one of the lower restrictions in that calculation.

## Ordered equations

Write $J$ for the restriction to four quadratics and four ordinary slots. Use $K_j=\ker\Psi_j$ and write $D$ for the alternating Lie action on the ordinary slots, restricted to $K_{j+1}$ on an input on $K_j$. Thus $D^2=0$ and closure implies $DJ=0$. We work at first on ordered slots, using full vector jets. The vanishing of $J$ on ordinary vector orders below three makes the closure equation valid also on constants. We seek
$$
                      J=DF\quad\text{on }K_4.                     \tag{1}
$$

Choose any ordinary vector as row five. The other ordinary momenta occupy rows two through four. Complete the frame with a first row. Consider also differential forms in the completing row, of scaling weight zero and annihilated by insertion of that row. A form of degree $a$ has completing degree $-a$ and $a$ extra covector arguments, alternating and tested modulo the completing row. The exterior differential $\delta$ in the completing row preserves these conditions and commutes with $D$, which acts only on the four ordinary arguments.

Use the [leading action and horizontal weights](five.md#ordered-three-row-equation) with active vector polarization. For insertion number $j$ the active order is $m+4-j$, where
$$
             m=d-3-\sum_{\substack{1\le i\le4\\\text{horizontal weights}}} v_i .
$$
The sum counts the four horizontal coordinates. Let $q=-v_1$ at a sorted horizontal weight. The active spectator weight $d$ and $q$ satisfy
$$
                    q\ge 2+a,\qquad d+q\ge7,\qquad d\le12 .
$$
Indeed the extra covectors have no completing label at the frame, and the completing degree has decreased by $a$. For the combined completing and active count, their possible negative labels cost at most $a$, canceled by that same decrease. Now use the [shape bounds](five.md#linear-slots). The three ordinary spectator polarizations contribute at most three upper labels to $d$. Sorting and passage to a dominant weight preserve these inequalities. Also $d\ge2-a$.

The [rank calculation](four.cpp) uses $q\ge2$, $d+q\ge7$ and $j-2\le d\le12$. For $j=4$ it uses $m\ge3$. For $j=1,2,3$ it uses $m\ge0$. These include the three cases needed below, degrees $0,1,2$ of completing forms at $j=4,3,2$ respectively, and also degree zero at $j=3$ starting at active order one. Write $k_j$ for the multiplicity of the given horizontal type on $K_j$ with active polarization. The rank bounds on the leading actions out of these spaces are
$$
          r_0=0,\qquad r_j=k_j-r_{j-1},\qquad 1\le j\le4.
$$
There is no predecessor with zero insertions at the required negative horizontal weight. These bounds give exactness by $D^2=0$. As in the [fivefold proof](five.md#leading-ranks-and-extension), a solution on the invertible chart follows by increasing active order and then decreasing spectator weight at each order. Only components matching the original homogeneities are needed. In particular (1) is solvable with active order at least four on $F$.

### Rank verification

The [characters](four-weights.py) use the same Lie chains as at five insertions. Through grade four use all dominant torus weights. In grade five use those with the two largest net lower counts summing to at least six and also $(-3,-2,-1,0,1)$. There is one additional term $L_6$ at the right end of the grade-five chain. The last arrow onto it is surjective by [generation](../README.md#the-three-terms-in-total-degree-twenty-one). The preceding two ranks exhaust the available dimensions by the same chain test. In these grades the Euler multiplicities are nonnegative, so the lower bound on the kernel dimension is the ordinary alternating sum already at each torus weight. The modular dimensions agree. Thus all modular cycles used lift over the localization at the prime.

For some of the larger matrices the code first finds $r$ independent equations on a cycle by sparse elimination. With $N$ unknowns and prescribed kernel dimension $k$, impose extra linear coordinates to reduce to at most 3200 free variables. The original equations still supply $N-k-r$ further pivots on this smaller space. This gives the same lower bound before the extra constraints. Every sampled cycle is checked on all original equations. Permutations and off-diagonal matrix units on the five labels give tests on the desired weights, as in the [certified cycle calculation](five.md#certified-bracket-relations). The two primes give 306 horizontal types, with $24,276,1158,2642$ nonzero rank tests at $j=1,2,3,4$ respectively, counting the allowed values of $d$.

## Removing the completing row

Differentiate (1). Since $D\delta F=0$ on $K_4$, the degree-three calculation gives
$$
                 \delta F = D R\quad\text{on }K_3 ,
$$
where $R$ is a completing one-form on $K_2$ of active order at least five. Then $D\delta R=0$. A completing two-form has actual negative first weight at least four. A predecessor on one quadratic has at most two such lower labels. Thus the degree-two action is injective on these components, so $\delta R=0$. Here and below one may impose the actual first weight after solving, as the equations preserve all four horizontal weights.

We prove that $R=\delta U$ with the same active order. At a frame $\delta$ is the commuting system of the four shears $E_{1i}$ for $i=2,3,4,5$. The radial condition leaves these four directions, with the coefficient shifts given above. The dual complex is Lie homology of their abelian algebra on the argument tensor, at total first weight zero. In chain degree $a$ each shear contributes one to this weight. Its degree-one homology at zero vanishes as follows.

Start with unrestricted ordinary polarizations. With $t$ spectator potential factors omitted, the argument tensor is the determinant and auxiliary representation of shape $\lambda$, tensored with $K_2$, the vector polarizations and $s-t$ covectors. Any irreducible summand with increasing weights $\alpha_1,\ldots,\alpha_5$ has
$$
                \alpha_1+\alpha_2\ge 7+s-4-(s-t)=3+t.
$$
This remains valid if some vector factors are omitted. By Kostant's Lie algebra homology formula for the line parabolic, degree $a$ has first weight $\alpha_{a+1}+a$. Indeed the minimal shuffle moves the $(a+1)$st entry of the increasing shifted weight to the first place. For $1\le a\le4$ this is at least $\lceil(3+t)/2\rceil+1>t$ since $0\le t\le3$. Hence positive homology vanishes in weights at most $t$.

Impose the vector constraints one at a time. Each allowed vector space is the kernel of projection onto its own row coordinate, a trivial shear quotient of first weight zero. The long exact sequence gives the same vanishing, using also the result with that vector omitted.

For a potential impose the quotient by $e^i$ for its own row $i\ne1$. Induct on the number of imposed quotients, allowing any $t$ omitted potentials. For positive degrees above one the same long exact sequence suffices. In degree one, writing $Z$ for the tensor with this potential omitted as well, we need injectivity of
$$
          H_0(Z)\longrightarrow H_0(Z\otimes E),\qquad
                        x\longmapsto x\otimes e^i
$$
in first weights $l\le t$. Here $E$ is the full covector space. If $x\otimes e^i$ is a sum of shear images, write $y_j$ for the coefficients of $e^1$ in their preimages indexed by $E_{1j}$. Their first component gives the cycle equation $\sum_{\substack{2\le j\le5\\\text{shears}}} E_{1j} y_j=0$ on the four shear directions. This cycle has total first weight $l+1\le t+1$, hence is a boundary by the inductive assertion for $Z$. In particular each $y_j$ is a sum of shear images. The $e^i$ component of the initial equality now gives the same for $x$, proving injectivity. This completes the induction and proves the claimed exactness for completing one-forms. All other row homogeneities are preserved by the complex, so we retain the active order.

Replace $F$ by $F-DU$. It is independent of the completing row and still solves (1). The [four-momentum extension](../pure-nine/#four-independent-momenta) makes it polynomial, including the gradient constraints. At this point $F$ is defined on $K_3$. We can extend it equivariantly on the three quadratic labels whenever needed.

## Simultaneous vector orders

Repeat the construction separately with every ordinary vector as active row. Every resulting $F$ has order at least one in every ordinary vector, since fixing a vector of order $l$ leaves three momenta and $l+6+s\ge7+s$. The difference $F'-F$ between two choices is $D$-closed on $K_4$. The degree-three calculation starting at order one gives
$$
                       F'-F = D B\quad\text{on }K_3.
$$
Here $B$ is on $K_2$ and initially rational. Differentiating in the completing row gives $D\delta B=0$. A completing one-form requires at least three lower first labels, impossible on one quadratic. Thus degree-two exactness gives $\delta B=0$ and the four-momentum extension makes $B$ polynomial.

The ordinary vector orders in $B$ are at least three by $l+4+s\ge7+s$. Two vector orders at most four are impossible by $4+8+s<13+2s$. For each vector slot let $F'$ be the solution of order at least four in that slot. Add to one initial $F$ the action of just the part of the corresponding $B$ of orders three and four in that slot. This changes $F$ to agree with $F'$ through order three there. The other slots still have order at least four in the correction, since the action lowers just one order by one. Doing this for every vector gives a common solution of orders at least four. Alternate ordinary vectors and symmetrize currents. Extend from $K_3$ by an equivariant section and alternate the distinguished quadratic placements. The resulting boundary removes $DF$ without reintroducing a fivefold value, since any additional quadratic bracket would give an ordinary cubic.

## Two cubic slots

The remaining fourfold restriction is $G\circ\Psi_4$ for a polynomial $G$ on one cubic and two quadratics, obtained by a section on these labels. Its four ordinary arguments have vector orders at least three. There cannot be two additional cubics. They would supply only $3+4+6+s=13+s$ lower labels beside two momentum strips. For $s>0$ this is excluded by the shape bound. For $s=0$ that bound improves to fourteen because the hook contains a column of height four on $V$ and $\dim\Lambda^2\mathbb C^3=3$.

Write $S(A,B;X,Y)$ for the symmetric part of $G$ in its two cubic placements, with $X,Y$ quadratic. Closure on six quadratics and the vanishing on five imply
$$
                 \operatorname{Alt} S([X_1,X_2],[X_3,X_4];X_5,X_6)=0.
$$
At three remaining momentum rows, the two missing directions require total net lower count at least seven on these fields. The [exchange test](four-exchange.cpp) proves in these weights that $S$ is a sum of the symmetrizations in $A,B$ of
$$
        U([A,X],Y,B)-U([A,Y],X,B)+W([X,Y],A,B),
$$
where $W$ is skew in its first two slots. Each expression before symmetrization vanishes on $\Psi_4$ in the first cubic and two quadratics by the Jacobi chain identity. In 104 sorted weights the 469013 tests together with 12499 independent incoming coordinates have full rank 94671. Membership is a linear condition on the field labels, hence holds polynomially by density. Choose equivariant sections and subtract the corresponding unsymmetrized adjustment on the extra cubic. No other cubic overlaps occur. Now $G$ alternates between the two cubic placements, so extending on the distinguished fields defines a primitive. Its boundary removes the remaining fourfold restriction.

Run `sh four.sh | cmp - four.log`. The [two-prime record](four.log) uses the [shared leading matrices](five.hpp) and [residual elimination](../eight-transport/residual.hpp).
