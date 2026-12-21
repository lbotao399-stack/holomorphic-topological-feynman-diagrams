# The exceptional colour comparison at fourth order

Let the currents be the closed two-forms $D_1,D_2$ of the [two-column calculation](columns.md). At determinant weight four, the inclusion of their free jet algebras into the two positive gauge complexes induces an isomorphism on cohomology through length twelve. This holds at a point and after integration, with the two primary fields and their disk variations, and with the exchange projection. The proof compares ordinary colour tensors before substituting the jet labels. In particular it does not assume that higher-length classes disappear after integration.

## Colour tensors through thirteen slots

Use the [free Lie algebra and cyclic pieces](three.md#cohomology-of-the-source) on the label space $V$, first on distinct ordinary letters. Write $L$ for the free Lie algebra and $C_q$ for the adjoint coinvariants of $\operatorname{Sym}^q L$. For the Schur functor of two rows of length six use its diagonal adjoint coinvariants
$$
              D=(S_{(6,6)}L)_L .
$$
The new letter $D$ here denotes a colour module, distinct from the indexed gauge currents. At lengths twelve and thirteen its components are respectively
$$
 \begin{aligned}
 D^{12}&= S_{(6,6)}V,\\
 D^{13}&=(S_{(6,5)}V\otimes\Lambda^2 V)/
                              (V\otimes S_{(6,6)}V)
        = S_{(7,5,1)}V\oplus S_{(6,5,1,1)}V .
 \end{aligned}
$$
Indeed the first bracket replaces one box of $(6,6)$ by a pair, and there is one removable corner. The relation is the adjoint action of one letter. It is injective in this degree. Embed the two rows into two symmetric powers of degree six. Acting on the two rows gives different word lengths in the rows. For a single row the kernel of the map from $V\otimes\operatorname{Sym}^6 V$ to $\Lambda^2 V\otimes\operatorname{Sym}^5 V$ consists of the fully symmetric tensors, by antisymmetrizing the distinguished letter with a row letter. Simultaneous vanishing requires symmetry in all thirteen positions, excluded by the two-row projection. Pieri's rule gives the stated quotient.

The comparison source for one simple factor is the graded symmetric algebra on
$$
                          C_2\oplus C_8\oplus C_{12}\oplus D .
$$
Evaluate the first three pieces by the metric $B=\operatorname{Tr}_{\rm ad}/30$, the polarized eighth adjoint trace and the polarized twelfth adjoint trace. The two-row evaluation is given below. The following separation works on ordinary letters, before any dimension bound on the jet labels.

The [character calculation](fourth.py) compares every permutation class through length thirteen. In a Frobenius characteristic, denote the power sums by $p_r$ and the symmetric-power series variable by $s$. Poincaré–Birkhoff–Witt symmetrization and Möbius inversion give
$$
 \sum_{\substack{q\ge0\\\mathrm{symmetric\ powers}}} s^q
               \operatorname{ch}(\operatorname{Sym}^q L)
  = \prod_{r\ge1}(1-p_r)^{-b_r(s)},\qquad
 b_r(s)=\frac1r\sum_{\substack{d\mid r\\\mathrm{divisors}}}
                       \mu(d)s^{r/d},
$$
with $\mu(d)$ the arithmetic Möbius function. Indeed the logarithm is the sum of Adams transforms of $sL$ divided by their Adams indices. The [cyclic cut formula](three.md#character-comparison) multiplies the tail of this series at $s=1$ by $1-p_1$ to obtain $\operatorname{ch} C_q$. For $D$ use the two expressions above. The resulting [multilinear dimensions](fourth.log) are

| Length | $E_8$ invariants | Metric products | One octic with metrics | Twelfth | Two rows |
|---:|---:|---:|---:|---:|---:|
| 11 | 1,423,028 | 1,411,873 | 11,155 | 0 | 0 |
| 12 | 14,320,350 | 14,117,773 | 202,444 | 1 | 132 |
| 13 | 158,390,872 | 154,730,720 | 3,651,506 | 66 | 8,580 |

## Restriction to sixteen-dimensional rotations

Through fifteen letters there is room for at most one factor of cyclic degree eight or higher alongside the metric factors. Restrict to $\mathfrak{so}_{16}$ and average the restriction with its transform under a single orthogonal reflection. For vector eigenvalues $\pm h_i$ with $1\le i\le8$, write $\chi(t)=\operatorname{tr}_{16}\exp(tX)$. The adjoint of $E_8$ restricts to the second exterior power of the vector and a half-spin representation. Averaging exchanges the two half-spins. The resulting character is
$$
       \frac{\chi(t)^2-\chi(2t)}{2}
           +128\prod_{i=1}^{8}\cosh(th_i/2).
$$
Write the product as the exponential of the sum of its logarithms. In the degree-$q$ trace for even $q$ the single vector trace $\operatorname{tr}_{16} X^q$ has coefficient
$$
       16-2^{q-1}+64\,q!\,[t^q]\log\cosh(t/2).
$$
The factor $64$ uses the two vector eigenvalues for each $h_i$. Every other term is a product of vector traces of strictly smaller even degrees. By density of the regular semisimple locus this holds on the whole algebra. The [coefficients](fourth.log) at degrees $2,4,6,8,10,12,14$ are respectively
$$
                     30,\ 0,\ 0,\ -180,\ 0,\ -7560,\ 79200 .
$$

Polarize before substituting Lie words. A single vector trace of degree $q$ gives exactly the cyclic summand $C_q$ by symmetrization. All corrections involve products of lower cyclic summands. Reflection acts trivially on the metric, so it suffices to average the one high-degree tensor. All the even summands respect the reversal sign since reversal with a minus on each generator negates each Lie word. By the [disjoint rotation test](three.md#injectivity), products of reversal-even cyclic words are independent through sixteen letters. Project successively to the largest cyclic degree present. The nonzero diagonal coefficients give injectivity on metric products and on products with a single octic, twelfth or fourteenth trace through fifteen letters. In particular the octic assertion at order three also follows without the [reflection-odd minors](three.log).

It remains to separate the two-row tensor. The tests below also check the twelfth trace directly.

## Two Cartan tests

Use the adjoint matrices $\operatorname{ad}_X$ of a colour $X$. Let $\Omega_B$ act on the tensor product of two adjoints by the inverse of $B$ in the two actions. For the two new tensors use
$$
\begin{aligned}
 P_{12}(X)&=\operatorname{Tr}_{\rm ad}(\operatorname{ad}_X^{12}),\\
 F(X,Y)&=\operatorname{Tr}_{\rm ad\otimes ad}
 \left[(\operatorname{ad}_X\otimes\operatorname{ad}_Y
        -\operatorname{ad}_Y\otimes\operatorname{ad}_X)^6
        \Omega_B^2\right].
\end{aligned}
$$
A linear substitution in $X,Y$ acts on $F$ by the sixth power of its determinant. Polarization thus evaluates the two-row piece. Both tensors are invariant, so substitution of Lie words descends to adjoint coinvariants.

Use the orthonormal root coordinates $e_i$ with the 112 roots $\pm e_i\pm e_j$ for $i<j$, and the 128 half-sign roots with an even number of minuses. Thus the Cartan restriction of $B$ is twice the Euclidean product. Choose
$$
 \begin{aligned}
  x&=e_1+\mathrm i e_2,\qquad
  y=e_3+\mathrm i e_4+e_5+\mathrm i e_6,\qquad z=x+y,\\
  \alpha&=e_7+e_8,\qquad H=\alpha^\vee .
 \end{aligned}
$$
The plane of $x,y$ is totally isotropic and perpendicular to $\alpha$. Let $E_+,E_-$ be opposite root vectors with $[E_+,E_-]=H$.

For Cartan arguments sum the twelfth root powers for $P_{12}$. To compute $F$, let $r,s$ range over the roots and put $m=(r,s)$ in the Euclidean product. The diagonal entry of $4\Omega_B^2$ on the root pair is
$$
 n(r,s)=m^2+
     \sum_{\substack{u\\\mathrm{roots}}}
          \max\{-(r,u),0\}\max\{(s,u),0\}.
$$
Indeed $2\Omega_B$ is self-adjoint for the compact Hermitian metric. Its Cartan part has eigenvalue $m$ and the other summands change the two weights by $u,-u$, respectively. The squared raising coefficient on a root vector is one for inner product $-1$, two at the opposite root by the root $\mathfrak{sl}_2$ triple, and zero otherwise. These output weights are mutually orthogonal. The values of $n$ at $m=-2,-1,0,1,2$ are $64,32,12,2,4$. Zero-weight inputs make no contribution to $F$. Thus
$$
 F(X,Y)=\frac14\sum_{\substack{r,s\\\mathrm{ordered\ roots}}}
        n(r,s)\big(r(X)s(Y)-r(Y)s(X)\big)^6 .
$$
Write subscripts $X,Y$ on $F$ for ordinary derivatives in those arguments. The [integer calculation](fourth.log) gives
$$
 P_{12}(z)=-28350,\qquad P_{12}''(z)[H,H]=997920\,\mathrm i,
 \qquad F_{YY}(x,y)[H,H]=432000\,\mathrm i.
$$

At length twelve all brackets vanish on Cartan inputs. Metric products vanish on $z$. At $(x,y+tH)$ each metric costs at least two powers of $t$, and a single octic needs two metrics. Thus the two tests separate the new summands, of distinct shapes.

## One bracket

The twelfth cyclic piece at length thirteen has shape $(11,1,1)$, by subtracting the adjoint relation from $\operatorname{Sym}^{11}V\otimes\Lambda^2 V$. Evaluate $P_{12}'(z+tH)[[E_+,E_-]]$ to first order in $t$. Its linear coefficient is the nonzero second derivative above.

For $(7,5,1)$ take
$$
                 F_Y(X,Y)[[X,Z]] .
$$
This is highest since adding $X$ to $Y$ preserves the expression, and replacing $Z$ by $X$ or $Y$ gives zero by skewness or adjoint invariance. Substitute $X=x+uE_+$, $Y=y+tH$, $Z=E_-$. The coefficient of $ut$ is $432000\,\mathrm i$, since $[X,Z]=uH$.

For $(6,5,1,1)$ take
$$
 \operatorname{Alt}_{A,B',U,W}
                F_{XYY}(X,Y)[A;B',[U,W]]
          \big|_{(A,B',U,W)=(X,Y,E_+,E_-)} ,
$$
where the alternation is unnormalized and acts only on the four direction slots. Before evaluating the last two slots, alternation gives the highest condition in those slots. Shearing $Y$ by $X$ adds a term from $F_{YYY}$ symmetric in the first two directions and hence killed by alternation.

Set $X=x,\ Y=y+tH$. With the root pair in the bracket the two orders give $2(30+5)F_Y[H]$. Here the first coefficient follows by homogeneity, and $F_{XYY}[Y;X,H]=-F_{YY}[Y,H]=-5F_Y[H]$ follows by differentiating $F_{YY}[X,H]=0$. Brackets with $X$ give zero. Bracketing $Y$ with a root vector gives the remaining $4(6+1)2t F_{YY}[E_+,E_-]$ by the same two derivative identities. At $t=0$ the root $\mathfrak{sl}_2$ fixes $x,y$ and implies $2F_{YY}[E_+,E_-]=F_{YY}[H,H]$. The linear coefficient is therefore
$$
                   (70+28)\,432000\,\mathrm i=42336000\,\mathrm i.
$$

In each of these length-thirteen tests there are two opposite root slots and eleven Cartan slots. A nonzero scalar factor containing one root must contain both. Each pure Cartan metric costs at least two powers of $t$. In the factor with the roots every nonzero bracket except possibly the one joining the two roots costs a factor of $t$, by orthogonality to $\alpha$. A lone octic needs five brackets and a lone metric eleven. If the roots occur in a metric beside a pure Cartan octic, that metric has five slots and needs three brackets. Thus all earlier products have zero linear coefficient. The three new irreducible shapes are distinct. The character comparison now proves an isomorphism of ordinary colour tensors at each length through thirteen.

## The integrated comparison

Substitute the positive jet labels with their permutation signs. Each colour isomorphism is equivariant before substitution. Total translation acts on the labelled jets alone, by the sum over slots. Consequently the same map is an isomorphism at each of these lengths after taking the ordinary quotient by total derivatives. This step uses no vanishing assumption in higher lengths. The differentials agree by substitution of the bracket in a jet, and the terms with an undifferentiated gauge field vanish by adjoint invariance.

The [cyclic calculation](three.md#cohomology-of-the-source) works on four odd derivative directions. Decreasing blocks now have length at most four and the same simplex argument leaves only weakly increasing words. In positive weight the cyclic cohomology representatives of $C_q$ are the hooks $(q,1^j)$, $0\le j\le3$, obtained by applying $j$ different odd total derivatives to $X_1^q$. Thus $C_2$ gives the current jets, while $C_8,C_{12}$ contribute no cohomology inside $(5,5,5,5)$. The exterior resolution of total derivatives preserves this comparison. Its cohomology in positive exterior degree is supported at weight at most five by [the syzygy bound](columns.md#passing-to-the-integrated-equation). The bound applies to the cyclic pieces since each fixed colour projection is a direct summand of a tensor of positive jets.

For $D$ use the natural chain map
$$
           (S_{(6,6)}L)_L\longrightarrow C_6\otimes C_6 .
$$
Embed into two symmetric rows and then impose the adjoint relations independently in each row. At length twelve there are no bracket relations in either space. The inclusion of the two-row summand is split by a permutation projection, so it stays injective after taking total derivatives. The target has no term below length twelve. Its cohomology vanishes in this rectangle both before and after integration by the preceding hook calculation, since each hook starts with six. Hence its outgoing differential at twelve is injective, and so is the outgoing differential on $D$.

Tensor the comparison for the two factors, adjoin the primary fields, and take the exchange projection. The first additional $D$ already uses length twelve, so at this length there is no other field with it. The disk differential acts on the primary fields through the quadratic currents and their products. In the sector without $D$, filter by primary count as in [the current comparison](columns.md#passing-to-the-integrated-equation). The leading calculation commutes with translations and tensor products. The resulting current inclusion induces an isomorphism through length twelve. For the length-twelve kernel one needs only the degree-thirteen colour comparison just proved. The contractible sum of gauge currents and the two-form primary may now be removed exactly as at second order.

Run `python3 -IB fourth.py | cmp - fourth.log` with NumPy.
