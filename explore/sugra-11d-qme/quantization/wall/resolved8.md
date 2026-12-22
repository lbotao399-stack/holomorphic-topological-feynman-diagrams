# The exceptional comparison after the colour lift at eight

At determinant order eight use the [smaller model](minimal/) with [the indicated products omitted](first19/). Write $d_X$ for vector transport, $d_g$ for positive gauge splitting, and use $h$ positive vectors and $q$ gauge inputs after integration, with $40+h$ derivatives. We establish two statements independent of the last evaluation tests.

1. A closed cochain of total degree twenty in the quotient by the two specified relation images lifts to a closed cochain before dividing by either image.
2. Every such lifted cochain is a boundary plus a transport-closed polynomial in positive vectors and the jets of the free closed metric two-form.

Here and below an arbitrary total boundary may be subtracted. No claim of representative-level equality under an arbitrary section of the colour map is needed.

## Corrected action of all vector fields

First pass to ordinary vector cochains, allowing translations among the arguments. Projection on the coefficient of the five translations followed by integration lowers the degree by five. With $h'$ ordinary vectors take $35+h'$ derivatives. Indeed at $h'=h+5$ this is $40+h$. In the filtration by the number of positive vector arguments, the first differential is translation transport. At $5-j$ translation arguments and $h+j$ positive vector arguments the Koszul weight including the $j$ resolution indices is
$$
               40+h+4(h+j)+j=5(8+h+j)>5+4(h+j).
$$
The [syzygy bound](current.md#integration-and-gradient-shifts) kills positive translation homology. This works also for a fixed ordinary colour summand or action kernel since all projections split on the permutation modules of the $q$ letters. In particular the argument also excludes ordinary cohomology in vector degrees below five. The top coefficient intertwines the differentials up to the fixed volume sign. A returned translation contributes the trace of a Jacobian, zero by divergence. This is the [fixed-count comparison](branch.md#translation-comparison-at-fixed-count) with scalar gauge jets. Filtering next by gauge count permits the term $d_g$.

For free graded Lie $L$ on the positive gauge jets resolve the diagonal coinvariant $(S_\lambda L)_L$ by Lie chains with coefficients in $S_\lambda L$. A chain of length $j$ on $q$ gauge letters has degree $q-j$, including the coefficient letters. Keep cyclic spectators with their own differentials. Write $Q$ for the gauge splitting before taking coinvariants, $d_{\rm CE}$ for the chain differential and $\iota_z$ for multiplication by a suspended Lie element $z$ in the chains. For an even test vector $v$ take
$$
 Z_v=v^i A_i,\qquad \delta_v A_I=T^I Z_v,\qquad |I|>0 ,
$$
where $A_i$ is a first gauge jet and $T^I$ differentiates the product in the indicated directions. Test vectors are external parameters for each evolutionary variation.

By the [insertion identities](sixteen/sixteen.md#a-transport-lift-through-the-relation-complex),
$$
 \begin{aligned}
  [Q,\delta_v]&=\operatorname{ad}_{Z_v},&
  [d_{\rm CE},\iota_{Z_v}]&=\operatorname{ad}_{Z_v},\\
  [d_{\rm CE},\delta_v]&=0,& [Q,\iota_{Z_v}]&=0 .
 \end{aligned}
$$
Thus $-(\delta_v-\iota_{Z_v})$ commutes with $Q+d_{\rm CE}$. It gives a strict vector action, including nonconstant test fields. On one letter
$$
 \begin{aligned}
  \delta_v Z_w-\delta_w Z_v
     &= w^i T_i(v^j A_j)-v^i T_i(w^j A_j)
       =-Z_{[v,w]},\\
  [\delta_v,\delta_w]A_I&=-T^I Z_{[v,w]} .
 \end{aligned}
$$
The second derivatives of the gauge letter cancel by symmetry. Since $[\delta_v,\iota_{Z_w}]=\iota_{\delta_v Z_w}$ and the suspended first jets commute,
$$
 [-\delta_v+\iota_{Z_v},-\delta_w+\iota_{Z_w}]
                   =-\delta_{[v,w]}+\iota_{Z_{[v,w]}} .
$$
Use ordinary negative transport on the cyclic spectators. Consequently the vector Chevalley–Eilenberg differential on this resolution squares to zero and the augmentation to the vector complex of coinvariants is a chain map. In particular we may take successive vector insertions before passing to the integrated quotient.

## The augmentation kernel

Filter the kernel of this augmentation by gauge count, counting all gauge letters including spectators. The insertion of $Z_v$ and the splitting $Q$ raise this count. At fixed count take Lie homology first. Since the enveloping algebra of a free Lie algebra is the tensor algebra, its trivial module has a free resolution of length one. The augmentation removes degree zero. The sole remaining term is chain degree one, the kernel of
$$
 V\otimes S_\lambda L\longrightarrow S_\lambda L,\qquad
                         z\otimes P\longmapsto\operatorname{ad}_z P ,
$$
where $V$ is the generating letter space. The letter resolution is natural under linear substitutions of $V$, hence also for the vector action at fixed count. Use the preceding translation comparison on this term. For a lifted degree-twenty cocycle the connecting group in the ordinary complex has degree $20+5+1=26$. Its fixed-count test is therefore
$$
                   (q-1)+(h+5)=26,\qquad h=22-q .
$$
All filtrations are finite in each tested degree. In the resolved complex $q-j\ge0$, so the number of vector slots is bounded. Every gauge letter has at least one derivative and the total derivative count is fixed by the number of vector slots.

With no cyclic spectators the required actions are as follows. The first three columns use respectively the [two-vector](two8.md), [one-vector and scalar](shear8.md) supports.

| Slot type | 20 letters | 21 letters | 22 letters |
|---|---|---|---|
| $(6,6)$ | [all](action22/) | [third row below five](action22/) | [third row below five](action22/) |
| $(10,4)$ | [height at most eight](marked22/a4.md) | [height at most eight](marked22/a4.md) | [two-position transfer](transfer/) |
| $(5,5,5)$ | [all](action/) | [marked](marked22/) | [marked](marked22/) |
| $(8,4,4)$ | [all](action/) | [all](action/) | [marked](marked22/) |
| $(15,3),(13,5),(12,6),(11,5,2)$ | [all](action/) | [all](action/) | [all](action/) |

For $q\le19$ use the [small action bounds](action/), including the [marked calculation](action/marked/). With additional cyclic spectators at least two letters are on other factors. Thus at most twenty remain on the action. At twenty the only needed restriction is height at most eight for $(10,4)$. The full scalar support at twenty-two has this bound and every subshape inherits it. This proves zero on the whole connecting diagonal, including all products in this model.

## Computing the resolved complex

Now take internal cohomology first, before vector cohomology. The abelian projection from $L$ to the five odd first jets is a quasi-isomorphism by the [tensor cobar calculation](current.md#relative-colour-calculation) and the primitive summand. The map also computes the chains with Schur coefficients, by filtering by chain length and using exactness of the finite Schur projections. On the abelian target the chain differential is zero. The projection is used here for internal cohomology. We do not assume that it commutes with arbitrary nonlinear vector fields.

Odd first jets transpose the slot shape. Thus a first row longer than five gives zero. Only $(5,5,5)$ remains, giving the determinant cube in gauge degree fifteen. The five suspended first jets are commuting polynomial variables of degree zero. On this internal cohomology the action of a constant vector in direction $i$ is multiplication by the corresponding suspended variable minus spectator differentiation $T_i$. Indeed the projection to first jets kills a translation of every gauge jet on the Schur factor, and insertion of a first jet commutes with the projection. Resolve translations first in the vector cochains. Including the positive vector arguments among the spectators, the five operators are conjugate to multiplication by five independent variables by translation of the polynomial arguments by the commuting operators $T_i$. Equivalently polynomial division eliminates one variable at a time, with remainder given by applying $T_i$ to its coefficient. This calculation preserves the derivative grading. Only the five-translation coefficient survives, represented without suspended generators.

Represent the determinant cube by the chain of length zero on first jets. On a vector field vanishing at the point its action is the Jacobian action, with zero trace. There is no insertion since the vector value is zero. Together with the top-translation description this gives precisely point transport on the spectator jets. For the metric spectators take the closed current representatives. These are natural for vector transport and [compute the cyclic cohomology](current.md#relative-colour-calculation). Consequently with $w$ such currents the remaining positions satisfy
$$
                       h+2w=5,\qquad 8-3=5
$$
for the count and the residual determinant power. The [point calculation](point8/) excludes $w>0$ by the missing determinant directions and gives rank thirteen on the thirteen possible terms at $w=0$. This proves the resolved vanishing. By the augmentation result all Schur sectors are boundaries. In the purely cyclic sectors the same hook calculation, followed by vector transport and the translation comparison, leaves exactly polynomials in positive vectors and the free metric current. This proves the second statement.

## The two relations

For the seventeen-letter relation the source has slot type $(7,5,5)$, now in integrated degree twenty-one. The connecting calculation instead requires $h=23-q$. Up to twenty-two letters [excess at most five](action/) suffices. At twenty-three apply the [scalar action bound](point8/#the-755-action-at-twenty-three-letters). The first row seven gives zero in the resolved comparison. Hence the source has zero total cohomology in degree twenty-one. The [substitution kernel](descend22/) has zero total cohomology in degree twenty-two. The exact sequence from the source to its image therefore gives zero for the image in degree twenty-one.

For the nineteen-letter relation of type $(12,6,1)$ use its [three projections](marked19/#projections) to the added eighteen-slot summands. The first relation has no projection there. Thus the [substitution argument](marked19/#passing-to-the-image) still gives zero degree-twenty-one cohomology of the second image after dividing by the first. First lift across this second quotient, then across the first. This proves the first statement without adjoining products of either relation.
