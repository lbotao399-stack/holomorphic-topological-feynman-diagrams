# Two-dimensional wheels for the interval strings

The [six-dimensional pairing](lattice.md#the-interval-and-its-segments) gives a sum of squares of jumps. The same quadratic form follows by adding chiral two-point diagrams at the ends, on the bulk segments and across the links.

## Pullback and self-intersection

Use the chirality of [Shimizu and Tachikawa, (2.4) and footnote 6](https://arxiv.org/pdf/1608.05894#page=5). This reverses the overall sign of [Kim, Shiu and Vafa (17)](https://arxiv.org/pdf/1905.08261#page=4). Include the centre of mass. Write $T_2$ for the worldsheet tangent bundle and $L,R$ for the two spin bundles of its four normal directions **within** six dimensions. The six-dimensional tangent class restricts to
$$
 p=p_1(T_2)-2c_2(L)-2c_2(R).
$$
For $Q$ of multiplicities $q_0,\ldots,q_N$ in interval order, with $x_i=\operatorname{Tr}_{248}F_i^2/120$, inflow gives
$$
 \begin{aligned}
 I_4&=-\frac{Q^2}{2}(c_2(L)-c_2(R))
       -Q\cdot\left(-\tfrac p4 a+x_1 b_1+x_2 b_2\right)\\
 &=\frac12\sum_{\substack{1\le j\le N\\\mathrm{brane\ jumps}}}
      (q_{j-1}-q_j)^2(c_2(L)-c_2(R))
      -\frac{q_0+q_N}{4}p-q_0 x_1-q_N x_2 .
 \end{aligned}                                                     \tag{1}
$$
The first term comes from the self-intersection of the string source. Its coefficient is one half the pairing, since the square of a Thom class integrates to the Euler class on the string. The terms linear in $Q$ are the cross terms of the same square. Equation (1) uses the gravitational and gauge backgrounds of the compact theory.

For a chain ending on the $N$th five-brane from the left, take $q_N=0$. In the local limit also retain the six-dimensional R-symmetry bundle $I$ and transverse flavour bundle $F$. They are the two factors called $R,L$, respectively, in the [normal bundle inside the wall](estring.md#separating-branes). The individual source measured there is
$$
 dH_j=x_1+p/4+(j-1)c_2(F)-j c_2(I).
$$
The linear term including these backgrounds is
$$
 \begin{aligned}
 -\sum_{\substack{1\le j\le N\\\mathrm{branes}}}(q_{j-1}-q_j)dH_j
  &=q_0(-x_1-p/4+c_2(I))\\
  &\quad+\sum_{\substack{1\le j<N\\\mathrm{bulk\ segments}}}
               q_j(c_2(I)-c_2(F)).
 \end{aligned}                                                    \tag{2}
$$
Thus the unit step of the source fixes the two transverse coefficients of every M-string.

## Chiral heat wheel

For momenta $p_0=-p_1$ and edge fraction $t$, the two incoming currents are $-tp_0,(1-t)p_0$. The [half-density insertion](ewheel.md#two-free-wheels) adds half the incident external momentum. Dividing the two vector symbols by the respective tangent insertions $p_i(v_i)$ gives $1/2-t,t-1/2$. The gauge, mixed and tangent integrals are
$$
 \int_0^1 1\,dt=1,\qquad
 \int_0^1(1/2-t)\,dt=0,\qquad
 \int_0^1(1/2-t)(t-1/2)\,dt=-1/12 .
$$
Use the local index polynomial, with the universal momentum determinant stripped as in the [four-gon calculation](ewheel.md). On an identical pair of backgrounds the complex determinant has divisor two. The diagonal contribution of a complex left-moving fermion of weight $w$ of $\mathrm i F_{\rm gauge}$ is therefore $w^2/2-p_1(T_2)/24$. A real fermion has half this polynomial. A right mover enters with opposite sign. An $SU(2)$ doublet with weights $\pm u$ has $c_2=-u^2$.

## Nodes

Use the independent spectra in [Tables 2 and 3](https://arxiv.org/pdf/1608.05894#page=7). For $q$ strings on an end segment, $N>0$, the $O(q)$ vector has real left movers in the antisymmetric tensor times the $R,I$ doublets. The symmetric tensor has real right movers in the $L,I$ doublets. There are sixteen real left-moving fundamentals. The defining orthogonal trace gives
$$
 \operatorname{tr}_{\wedge^2}F_{\rm gauge}^2=(q-2)\operatorname{tr}_q F_{\rm gauge}^2,\qquad
 \operatorname{tr}_{\operatorname{Sym}^2}F_{\rm gauge}^2=(q+2)\operatorname{tr}_q F_{\rm gauge}^2
$$
by adding pairs of weights with and without the diagonal. Hence $4(q-2)-4(q+2)+16=0$. The $112$ roots and the $128$ spinor weights in the $E_8$ adjoint give $\operatorname{Tr}_{248} F_i^2=30\operatorname{tr}_{16}F_i^2$. This checks the index of the embedding. The infrared enhancement is a physical input. The three contributions at wall $i$ are
$$
 \begin{aligned}
 &-\frac{q(q-1)}2\left(c_2(R)+c_2(I)+\frac{p_1(T_2)}{12}\right),\\
 &+\frac{q(q+1)}2\left(c_2(L)+c_2(I)+\frac{p_1(T_2)}{12}\right),\\
 &-q x_i-\frac q3 p_1(T_2).
 \end{aligned}
$$
Their sum is $q^2(c_2(L)-c_2(R))/2+q(c_2(I)-x_i-p/4)$.

For $q$ strings on one interior segment, the $U(q)$ adjoint has the same two real doublet pairs with opposite chiralities. Replace both tensor dimensions by $q^2$. The fundamental right movers form a complex $I$ doublet, the left movers a complex $F$ doublet. Both gauge traces cancel separately, including the central $U(1)$. So do the tangent traces. The result is
$$
 q^2(c_2(L)-c_2(R))+q(c_2(I)-c_2(F)).
$$

## Links and recombination

The link in [Gadde et al., §2 and (4.3)](https://arxiv.org/pdf/1504.04614) has one pair of Fermi weights and one pair from a twisted hypermultiplet per bifundamental weight. Write $z$ for the holonomy difference, $\epsilon_-,\epsilon_+$ for the $L,R$ Cartan roots. The determinant ratio at the indicated specialization gives
$$
 \frac12\left((\epsilon_-+z)^2+(\epsilon_--z)^2
       -(-\epsilon_++z)^2-(-\epsilon_+-z)^2\right)
 =-c_2(L)+c_2(R).
$$
Both the gauge terms and the gravitational anomaly cancel here. At ranks $q_{j-1},q_j$ this yields the cross term $-q_{j-1}q_j(c_2(L)-c_2(R))$ in (1). This is a check of the link polynomial on the available backgrounds. The cited type I′ quiver restricts the transverse fugacity. In particular the calculation does not assume independent transverse fugacities in that quiver or a microscopic compact theory with two orthogonal ends.

For any common multiplicity $q$, the two end nodes and $N-1$ interior nodes contribute $N q^2(c_2(L)-c_2(R))$ at quadratic order, cancelled by the $N$ links. For $N=0$ the self-intersection vanishes directly. In both cases the compact polynomial becomes
$$
 I_4(q f)=q\left(c_2(L)+c_2(R)-\frac{p_1(T_2)}2-x_1-x_2\right).
$$
At $q=1$ this gives $c_L-c_R=12$ and the level-one currents of both walls, in agreement with the [interval charge](lattice.md#the-interval-and-its-segments). For $q>1$ the equality concerns the local anomaly. The index of a bound state does not follow from it.

[Exact two-insertion integrals, chiral weights and jump tests](worldsheet.py) · [replay](worldsheet.log).
