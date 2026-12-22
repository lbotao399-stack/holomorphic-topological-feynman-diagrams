# Five vector arguments, one current and the lowest Clifford kernel

Use the [three tensor types](README.md) at determinant order nine. The coefficient consists of one closed two-form current, with its full Lie derivative, and a tensor in
$$
                (\det E)^3,\qquad
                (\det E)^2\otimes\operatorname{Sym}^2(\Lambda^2E),
$$
with only the linear vector action on the tensor. Its invariant point transport cohomology in degree five is zero.

For the first coefficient the remaining determinant exponent is six. This is exactly type 5 of the [one-current calculation](../eleven-cycle/), since there the tensor is $(\det E)^4\otimes\Lambda^5 E$ and $11-5=6$.

## Two quadratic insertions

For the second coefficient let $C$ be a transport cocycle. Write the two-form as the exterior derivative of a potential $\varepsilon e^{p(z)}$ with $\varepsilon$ a covector modulo $p$. In the dual frame absorb the two exterior pairs by complementary minors, giving the determinant power $9-2-2=5$ and two exterior triples of auxiliary **vectors**. This is the ordinary duality $\Lambda^2 E=(\det E)\otimes\Lambda^3 E^\vee$. The only remaining covector besides momenta and the inserted fields is the potential polarization.

Two linear insertions vanish by width. Their two derivatives and the potential polarization can supply at most three indices in a direction missed by the four remaining momenta. The required count is five. Invariance and Cartan's identity give zero on any linear field by perfectness. Use the [four-momentum shear test](../eleven-six/#two-quadratic-contractions-vanish) with three vectors and one current. At four independent momenta $e^1,\ldots,e^4$, the fifth component must occur five times. Thus on two quadratic insertions the only entries to test have
$$
               Y=(z^5)^2 e_j,\qquad Z=(z^5)^2 e_k,\qquad
                 \varepsilon=e^5,\quad 1\le j<k\le4 ,
$$
and all ordinary and auxiliary vector polarizations horizontal. Here $(e_i)^a,(e^i)_a$ are dual bases and $z^i=(e^i)_a z^a$.

For the other two horizontal labels $i,l$ put
$$
                   X=z^i z^l e_l-\tfrac12(z^i)^2 e_i .
$$
The three fields commute. Their triple contraction with $C$ vanishes identically. There are three remaining momentum strips and one strip for the common covector of $Y,Z$. The two derivatives of $X$ and the potential polarization allow only three more boxes in the missing direction. For $G(Y,Z)=\iota_Z\iota_Y C$ it follows that
$$
             \mathcal L_X G(Y,Z)+\mathcal L_Y G(Z,X)
                                 +\mathcal L_Z G(X,Y)=0 .           \tag{1}
$$
In the second term the action on momenta differentiates the shear of row $j$ by $e^5$ twice. That shear fixes the two lower slots of $X$, fixes $\varepsilon=e^5$ and cannot change the upper slots since they are horizontal. Hence the fifth count remains insufficient. The ordinary polarization corrections are zero because there are no fifth vector components. The one-form correction pairs $\varepsilon$ with $e_j$ and is also zero. Interchanging $j,k$ gives zero for the third term.

In the first term horizontal changes of frame preserve the inserted fields and the fixed potential polarization. A derivative acting on the one-form indices would pair it with a horizontal vector and vanishes. The [triangular calculation](../eleven-six/#a-quadratic-with-triangular-action) therefore acts on the three vector polarizations and the two auxiliary exterior triples. Let $\mu_i$ be five plus the number of vector labels $i$ in these slots. The diagonal is
$$
                 -\tfrac12\mu_i(\mu_i-1)
                    -\mathbf1_{\{\text{slot } i\text{ is a vector with label }l\}}\mu_i .
$$
The momentum of the current contributes to the determinant power just as the three others. At a current slot there is no vector-polarization correction. All off-diagonal terms lower the number of labels $i$. Consequently (1) gives $G(Y,Z)=0$ and by covariance and density all double quadratic contractions vanish.

## One quadratic insertion

Use the [five independent momenta](../eleven-cycle/#five-independent-momenta) for four vectors and the potential of the current. Return to the two exterior pairs. The remaining determinant exponent is seven. The two equal exterior factors are taken symmetrically, giving $10\cdot11/2=55$ unordered pairs of basis elements. As in the cited calculation every array for a four-cochain $T$ with the required alternation represents a polynomial, since the two exterior pairs and one potential cost at most three inverse determinants. Thus each of the vector momenta has order at least four. The current is represented by a polynomial satisfying the gradient identity.

Put $F(Y)=\iota_Y C$. For commuting quadratics the required and incoming equations are
$$
        \mathcal L_X F(Y)-\mathcal L_Y F(X)=0,\qquad
                         F(Y)=\mathcal L_Y T .
$$
Use [type 6](../eleven-cycle/check.cpp) and the same 825 pairs. The calculation checks the integral composition on all $825\cdot2452=2022900$ tested rows. The [two-prime ranks](current.log) are
$$
\begin{array}{r|r|r|r|r}
  \text{prime}&\dim F&\operatorname{rank}(T\mapsto F)&
       \operatorname{rank}(\text{commuting tests})&\text{quotient}\\\hline
 1009&165280&2404&162876&0\\
 1013&165280&2404&162876&0
\end{array}
$$
Indeed the incoming map has full column rank. Adding coordinate tests on its independent rows gives full column rank on $F$. Pivot counts modulo a prime give rational lower bounds, and integral composition gives equality. The residual substitution uses signed 64-bit accumulation with fewer than 3000 products of residues per pivot entry and the checked absolute row sum below $10^6$ for the original equations.

Thus $C-d_X T$ has zero quadratic and linear insertions, since $T$ already vanishes on them. Generation by these fields and Cartan's identity give $C=d_X T$.
