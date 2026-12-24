# Joint correction through seven vectors

Let $K$ be the [pure trace kernel](README.md) at determinant twelve and $K_S$ the [two-spinor kernel](../spin-eleven/) at determinant eleven. On two-spinor terms work modulo $f=m-l\ge7$, where $2m$ is Clifford degree and $l$ is relative spinor momentum order. Write $d=d_g+d_X$ and $d_S=d_g^S+d_X^S$ for gauge and vector differentials. Decompose the [spinor hexagon](../spin-ten/endpoint.md#the-image-at-a-point) $\mathcal B$ by the number of new vector arguments. Its part $B_j$ adds $5-j$ skew letters, and
$$
                d\mathcal B+\mathcal B d_S=0 .
$$

Consider integrated cochains $R\in K^{29}$ and $E\in K_S^{27}$, counting the two spinors. Their derivative weights are $60+h$ and $55+h$ at $h$ vector arguments. Suppose
$$
             dR=-\mathcal B E,\qquad d_S E=0\qquad(h\le7).       \tag{1}
$$
We allow changes by
$$
     (R,E)\longmapsto (R-dC-\mathcal B Y,\ E-d_SY),
                 \qquad C\in K^{28},\quad Y\in K_S^{26}.          \tag{2}
$$
Then both cochains can be made zero through six. At seven there is a well-defined corrected projection to eleven metric factors. If it is transport closed, it is transport exact, with an explicit lifting prescription below. The hypothesis on this projection uses the outgoing **metric** equation at eight. No full spinor equation there is required.

## The last spinor error

Throughout the point calculation superscripts on gauge groups count only skew letters. The [two-spinor proof](../spin-eleven/#returning-to-all-vector-fields) works through six with (1). Its relative quotient of strict excess at most four is unchanged, and each subsequent removal uses just one outgoing vector degree. Use (2) to arrange $E_{h\le6}=0$. Thus
$$
         d_g^S E_7=0,\qquad (dR)_{h\le6}=0,\qquad
                          (dR)_7=-B_0 E_7 .
$$

Use the point image
$$
               I=\operatorname{im}\big(
              B_0:H^{18}(K_S)\longrightarrow H^{23}(K)\big).
$$
As in the [point identity](../spin-ten/endpoint.md#the-image-at-a-point), take unrestricted spinor momenta before integration. The map commutes with translations. The scalar test-function argument with the half-density action on each spinor makes $B_1$ the gauge homotopy for positive vector fields, including the auxiliary projective fields. Thus the image is stable under translations, projective operators and vector transport. The [adjoint splitting](../#why-integration-costs-no-additional-gauge-degrees) on the pure side makes its inclusion injective also after integration with vector spectators.

For use below, the same splitting applies to kernels of the induced maps on spinor gauge cohomology. On each unrestricted spinor momentum monomial $p^\beta$ of degree $r$, use squared norm $(r+2)!\beta!$ with distinct monomials orthogonal. The adjoint of multiplication by $p_i$ on degree $r$ is $(r+2)\partial_{p_i}$. Indeed the scalar projective action contributes $(r-1)\partial_{p_i}$ and half the divergence of the field with components $z^i z^j$ in direction $j$ contributes $3\partial_{p_i}$. These are auxiliary inner products only. The half-density action commutes with gauge splitting by the Leibniz rule on a scalar times a half-density. Translation multiplies by the sum of the momenta. Projective action preserves the relative-order filtration by cancellation of the two terms raising relative order. Hence the discarded grades, their orthogonal complement and the harmonic representatives inherit the adjoint pair. Spinor gauge cohomology commutes with integration since the sum momentum gives the [free polynomial extension](../spin-ten/comparison.md#a-lift-on-all-gauge-orders).

The generators of $I$ modulo translations are a quotient of those of $H^{18}(K_S)$ with one extra determinant. At seven vectors the [spinor tests](../spin-eleven/#returning-to-all-vector-fields) exclude every passive linear type, including the cases with positive linear cohomology. Here passive means that only linear fields act on the coefficient after filtering by its derivative degree. Consequently integrated transport cohomology of $I$ vanishes at seven. This argument needs only the linear types of the generators. The [first-family counts](joint.log) give $23+283+3+39+3$ types counted separately by grade and current content.

Extend $R$ by zero above seven in $K$. The equation $d^2R=0$ shows that $d_X B_0 E_7$ is a gauge boundary. Injectivity with eight vector slots gives transport closure in $I$. Lift a transport primitive of $-[B_0 E_7]$ to $B_0Y_6$ with $d_g^S Y_6=0$. By
$$
              B_0d_X^S Y_6=-d_X B_0Y_6-d_gB_1Y_6
$$
the change (2) makes $B_0 E_7$ gauge exact and preserves $E_{h\le6}=0$. Temporarily add a seven-vector term $Z\in K$ with $d_g Z=B_0E_7$ to $R$. The result is closed through seven.

## Pure exactness through six

Apply the [two-copy resolution](README.md#the-54-transport-tests) in the quotient through seven. Write $G$ for the first complex, $V$ for the cycle complex, $d_0$ for gauge splitting including first-copy multiplication and $\delta$ for the signed multiplication into the second copy. At second-copy count zero remove all terms through six. At each step use the outgoing transport test to lift the transport primitive by a $d_0$-cocycle, then remove the $d_0$-boundary. The required vanishing at each position is exactly the [degree-twenty-nine calculation](README.md).

At count one remove through five. The remaining terms $A$ at seven in count zero and $B$ at six in count one satisfy
$$
           d_0 A=d_0 B=0,\qquad d_X[B]=-\delta[A] .
$$
The first map is
$$
 H^{22}(G)\xrightarrow{\delta}
   H^{21}(G)\otimes H^2(V)\ \oplus\ H^{19}(G)\otimes H^4(V).
$$
For the next step one must retain **both** preceding counts. Write $A_0,A_1$ for their remaining seven-vector terms after completing the first step. They obey
$$
        d_0 A_0=0,\qquad d_0 A_1=-\delta A_0.
$$
Take the point gauge complex in the quotient through second-copy count one, with differential $d_0+\delta$ there. The second map is the connecting homomorphism
$$
      [(A_0,A_1)]\longmapsto [\delta A_1]
             \quad\text{in}\quad H^{19}(G)\otimes\operatorname{Sym}^2 H^2(V).
$$
Indeed $d_0\delta A_1=\delta^2 A_0=0$ and changing the pair by a boundary changes $\delta A_1$ by a $d_0$-boundary. The source in degree twenty-two has a filtration by subquotients of $H^{22}(G)$ and $H^{20}(G)\otimes H^2(V)$. All omitted terms have first degree below nineteen.

Both maps commute with translations and the adjoint projective operators by the [two-copy image argument](../eleven-gluing.md#closure-through-six-gives-exactness-through-five). On the two-count quotient the same argument applies to $d_0+\delta$, since the auxiliary operators preserve each count and act by derivations on both multiplications. Thus taking gauge cohomology commutes with integration, each image injects after integration, and the generator bounds pass to the filtered source and both images. For the term with one current move translations of $G$ to the current. The [seven-vector passive tests](transport.md#six-through-eight-vectors) exclude all 460 generator types without a current and all 284 types from the eleven possible generators with one current.

At each of the counts one and two, after removing the terms through five in that count, $d_X[B]$ is transport closed in the corresponding image, with $B$ its six-vector term. Lift a transport primitive in the image to a gauge cocycle at six in the preceding quotient. Subtract its full differential. This leaves the preceding counts zero through six and makes the new $[B]$ transport closed. Remove it at six by the degree-twenty-nine calculation. This uses no separate gauge closure of $A_1$.

At count three and above there is no gauge class at six, since $29-6-6=17<19$. Remove terms through five using the equations through six, then the gauge boundary at six. Augmentation gives a primitive through six in $K$. Apply (2) with this primitive to the original $R$, discarding the temporary $Z$. Hence
$$
            R_{h\le6}=E_{h\le6}=0,\qquad
            d_g R_7=-B_0E_7,\qquad d_g^S E_7=0.                  \tag{3}
$$

## The corrected metric projection

At a point take pairs $(A,E)$ of skew degrees $(22,18)$ satisfying the last two equations of (3), with $A$ in place of $R_7$. Gauge boundaries are $(d_g C+B_0Y,d_g^S Y)$. Write $\pi_{11}$ for the projection to exactly eleven [cyclic Lie-degree-two factors](../spin-contact.md#projection-to-nine-degree-two-factors). It commutes with $d$ and has no inputs of skew degree less than twenty-two.

Only for the projection, pass to the **ambient** formal spinor complex and discard also $L<17$, with $L=2a+m+l$ and $a$ the number of old cycles. The [trace bound](../spin-contact.md#projection-to-nine-degree-two-factors) kills this subspace for every $\pi_{11} B_j$. The resulting ambient gauge cohomology vanishes at both seventeen and eighteen skew letters. Indeed the $f\ge7$ terms in the next degrees eighteen and nineteen have $L\le13,15$ respectively on the gauge page at fixed relative order. The [enumeration](joint.py) uses singleton, triple and quintuple counts $x,b,c$ and closed two- and four-form counts $s,r$:
$$
              x+3b+5c+2s+4r=q,\qquad m=x+b+c,\qquad a=s+r.
$$
Thus the discarded error can first be removed by the exact sequence for $f\ge7$. With only $L<17$ discarded, the [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives) leaves $x=l=0$ and $b+c$ odd. At seventeen these have $L\le15$, and at eighteen there are none.

Choose an ambient $U$ with $d_g^S U=E$ in this quotient. Send the pair to
$$
                         \pi_{11}(A-B_0 U).                       \tag{4}
$$
This is a gauge cocycle. A different primitive changes (4) by a gauge boundary, which is zero since its source would have twenty-one letters. The same argument kills all pair boundaries. In particular the choice of $U$ makes no assertion about a primitive in $K_S$.

Let $I_\pi$ be the point image of (4). It commutes with translations in the sense that translating a pair translates its image. Under a positive vector action use the pair $(d_X A+B_1E,d_X^S E)$ with primitive $-d_X^S U$. Its image is
$$
             d_X\pi_{11}(A-B_0 U)-\pi_{11}d_g B_1U
                          =d_X\pi_{11}(A-B_0 U).
$$
The equality uses the skew-degree bound. The point version follows by the same test function and half-density action used above. In particular this includes the projective operators. Thus $I_\pi$ has translation-invariant orthogonal complement in the pure gauge cocycles of the metric summand. Here one can take the inner product directly on that summand using the scalar jet norms. Its minimal derivative degree is twenty-two. The same translation estimate makes $I_\pi$ free and its inclusion injective after integration.

To bound generators, the gauge cohomology of pairs is an extension of
$$
      \ker\big(H^{18}(K_S)\xrightarrow{B_0}H^{23}(K)\big)
                  \quad\text{by}\quad
      \operatorname{coker}\big(H^{17}(K_S)\xrightarrow{B_0}H^{22}(K)\big).
$$
The spinor groups carry the extra determinant. Both ends are free over translations by the adjoint splittings. The same sequence computes the integrated groups with vector spectators, since the two single complexes commute with integration and both induced maps have split images. Thus the integrated point image is exactly the image on integrated pairs. Modulo translations its linear types are bounded by those of $H^{18}(K_S)$ and $H^{22}(K)$. On the pure side filter by the second-copy count as in the [degree-twenty-two calculation](../spin-ten/endpoint.md#translation-generators-of-the-image). Only $H^{22}(G)$ and $H^{20}(G)\otimes H^2(V)$ enter. The two lists already tested above apply to each subquotient. The spinor side has the same passive exclusions as $I$. Hence
$$
                        H^7(d_X,I_\pi)=0
$$
on the integrated coefficients at the specified weight.

## What still has to be tested

Suppose $R=d\widetilde H+W+\Phi(R_{12})$, where $\Phi$ is the [wall substitution](../../twelve.md#the-actual-identity-and-simultaneous-changes). Include the changes of (2) in $\widetilde H$ and $W$. If the corrected insertion $\pi_{11}(W-\mathcal B U_7)$ is closed through eight, (3) and the closed substitution imply transport closure of (4) at seven, by injectivity with eight vector slots. Thus (4) is a transport boundary in $I_\pi$. Equivalently, in the metric equation the seven-vector change from subtracting $R_7$ from $W$ is accounted for by $\pi_{11} B_0U_7$ and a transport boundary. The subtraction is in $K$ and gives the full formal equation through seven. Neither the ambient correction nor (1) may be dropped from this test.

## With one more outgoing spinor equation

There is a second option if the spinor error is closed even through nine. Then the [determinant-eleven spinor comparison](../spin-eleven/) gives a primitive **through eight**. To see this take the last step on the gauge page at $q=25-8=17$. In the [second family](../spin-eleven/second.md#the-two-differentials) the budget $q-19-2(\ell-17)-q_c-j$ is negative even at $q+1$. The third family needs $q\ge25$. At the [artificial ends](../spin-eleven/first.md#spatial-bounds) a negative column $m$ with excess $e=1+m+i\ge0$ and $i=0,1$ requires $16-m-e>15$ even-even singletons. The odd end would require $m'\ge7+15-2m'$ with $m'\le7$. In the free higher grades $(x,b,c)=(5,4,0)$ and the weight has first row at most ten and fourth row at least six after the strip, as in the [eight-vector image](../four-spin/endpoint-twelve.md#the-transport-image).

In the first family the enumeration gives $3+104$ types without a current and ten with one two-form before attaching the current. After the earlier exclusions just eight weights remain. All have $\lambda_1\le10,\lambda_3\ge5,\lambda_5=4$. Mark twice. The resulting degree-six weight $\nu$ has $5\le\nu_1\le12$ and $\nu_3\ge4$. The [504 marked tests](../four-spin/eight-four.md#a-marked-vector-test) leave only first row four. With positive linear cohomology there are at most five strict arguments, excluded by the lower lists. The outgoing equation at nine therefore supplies the last transport primitive. This alternative is independent of the seven-vector correction.

Run `python3 -IB joint.py | cmp - joint.log` here for the gauge counts and passive tests.
