# The two-spinor source for ten metric factors

Use the [tenth pure reduction](ten-pure.md), the [free representatives through seven](six-free.md) and the [closed eleventh insertion](../../eleven-nine.md). The first contact on two spinors with pure output is denoted by $B$, and the four-to-two contact by $G$. In particular
$$
 V=T^{[0]}(P,Z),\qquad S=T^{[2]}(P,Z)+G(C),\qquad d_SS=-\beta V .
$$
Here $C$ includes both metric completions. Use $a$ cyclic factors, Clifford degree $2m$ and relative spinor order $l$. Set $R=2a+m$, $L=R+l$ and $f=m-l$ as in the [preceding projection](next-projection.md). We construct a degree-twenty-four two-spinor cochain with the following properties through seven vectors.

* Its differential gives $S$ modulo $f\ge7$, $L<15$, an intact cyclic degree-four factor, and the exterior representatives specified below.
* Its image under $\pi_{10}B$ is a boundary. This assertion includes the transport of the coefficients in the primitive.

## The coefficient quotient

First integrate off the first spinor, leaving ordered differential operators at a point. Divide out $f\ge7$, $L<15$ and any intact cyclic degree-four factor. These are [differential subspaces](../spin-reduction.md#the-two-filtrations). At fixed skew count $q$ denote the following further quotient by $E_q$.

1. Above $L=15$ divide out the undifferentiated exterior triples and quintuples with metric jets, including their products and the scalar matrix. There are no singletons in these representatives.
2. At $L=15$ divide out all [exterior symbols](../spin-seven.md#the-symbol-at-l9), **including** singletons and the momentum of the second spinor. Here $L=15$ is already a symbol since lower $L$ was divided out.

The first subspace has zero positive gauge differential and its vector action is point transport. In the second subspace a first spinor derivative can create a singleton or close one path. Closing a singleton gives a metric current, closing a triple gives an intact fourth trace, and closing a quintuple alternates six spatial indices. Every other contraction lowers $L$. The positive gauge map on the ordered coefficients commutes with point transport. All statements allow independent coefficient jets with their natural transport. Negative formal transpose projection on the pair commutes with the differential. Terms of lower order in this projection lower $L$.

For $5\le h\le7$ the contact $\pi_{10}B$ on degree twenty-five factors through this quotient after projection to negative transpose. Indeed $q=23-h$ and a first-jet representative with $x$ singletons, $b$ triples, $c$ quintuples and $s$ metric currents has
$$
 q=x+3b+5c+2s,\qquad m=x+b+c,\qquad q-L=2b+4c-l.
$$
Above fifteen with $x=l=0$ a surviving odd $m$ would require $q\ge19$ since $L$ is odd. At fifteen the bound
$$
         2\,\#\text{cycles after }B\ \le\ 2a+m+5-v=20-l-v
$$
forces $l=v=0$, where $v$ is the number of additional vector vertices. At equality every path pairs with a single new matrix. A triple or quintuple then gives a symmetric fourth or sixth trace. Only singletons and metric currents can contribute, so $q=L=15$, requiring $h=8$. We handle this outgoing case separately. These arguments also show why the inequality $R\le14$ suffices to kill the contact but cannot be imposed as a gauge quotient.

## The source through seven

In the following estimates $h$ counts output vectors. Subtract $d_S J$ from $S$ with $J$ the [mixed Hessian primitive](mixed-mark.md) at four vectors. Its projected contact is zero. This leaves no four-vector source in $E_{19}$, since the five-vector marks still have a fourth trace in a tree and the old fourth traces in $G$ are untouched. The new term $-d_XJ$ at five has $R\le14$.

At seven keep separately the first-loop contribution from each of the two single marks of $Z'_7$ without a fourth trace, together with $G$ of its one-slot metric completion. Call their sum $S_Z(0)$, with zero additional vectors. Use $H$ at six for the span of the zero-additional-vector part of $G$ on the undifferentiated marks
$$
     [Q,Q,F,F]_4\text{ with five }D,\qquad
     [Q,Q,F,F,F,F]_6\text{ with four }D .
$$
Here $F=\partial A$ and $Q=[\Psi,\Psi]/2$ use the [wall bracket](five-source.md). Include arbitrary spatial tensor coefficients and old current jets, keeping the fixed pairings and Hessian multiplicities. This space is gauge closed and stable under point transport. The five new gauge letters are first jets and the volume is invariant. Only the old current jets can have nonlinear point transport.

In $E_{23-h}$ the remaining sources after these subtractions belong to
$$
 \begin{array}{c|c}
 h & \text{span}\\\hline
 5 & R\le14\\
 6 & H+\{R\le14\}\\
 7 & R\le14 .
 \end{array}                                                     \tag{1}
$$

* A product of two whole marked bilinears at four vectors without a fourth trace has $s\le4$ old metric currents. With $v\ge1$ additional transports a crossing has $R\le 2s+2+5-v\le14$. For a pair cut inside one bilinear there is one path and at most $\lfloor(6-v)/2\rfloor$ new cycles. At six vectors the corresponding products have $s\le3$, so both bounds work already at $v=0$. For the two undifferentiated marks in $H$ one additional transport vanishes by the [circle formula](README.md#the-first-spinor-loop). At seven the [local correction](six-free.md#paired-lift-on-the-new-representatives) has $R\le12$.
* All trees through seven retain a fourth trace except the tree on a seven-vector mark without one. The latter gives a triple with seven currents at $L=15$ or a quintuple below fifteen. A spin metric leaf in a tree on $P$ still retains the old fourth trace.
* In a loop on $P_6$ with two external spinors both fourth traces must be cut, so there are precisely two of them. After the cuts, four metric spectators, two skew segments and at most three ordinary gauge actions remain. Thus $R\le8+2+3=13$. With a spin metric slot already present in $P_6^{(1)}$ the only possible cut on both fourth traces uses the two skew flags. The two distinct factors are joined and the remaining spin metric has no Clifford ends. $G$ on $P_6^{(2)}$ retains both traces.
* For $Z'_5$ with an old fourth trace the [two-skew-flag estimate](next-projection.md#parts-of-the-source) is $2(s+r+1)+1\le13$. One spinor flag requires $r=1$. There are at most four metric currents, one path, one skew segment from the cut and at most four more actions. This gives $R\le14$. The same estimates apply at seven with fewer spectators. Two spinor flags or $G$ on their metric completion retain the old trace. This uses the single-path choice at seven.

The contact $\pi_{10}B$ kills $H$ through eight vectors. At zero additional vectors the two disjoint spinor contractions cancel by exchange. One scalar transport vanishes. At two there are exactly twenty skew inputs and every cycle would have to be a pair. The old cycles stay intact. Each of the five gauge jets in the first volume must pair with another first jet. Each such pair gives the same two-form $D$ up to the fixed metric factor. Alternation on the five volume slots vanishes on its support of dimension at most four. This polynomial identity holds also on the even ghost coefficients, including contractions where some of those five jets pair with each other.

## The seven-vector operators

Use independent operators $K_Z$ on five copies of $D$ with two-form output for the triple and four copies with scalar output for the quintuple. Give the operators free coefficient jets, assigned vector degree seven and ordinary operator transport. Let $S_Z$ use the full first loops on the two marks and their metric completions. The two needed identities, through total vector count eight, are
$$
       d_S S_Z=F_Z(K_Z)\ \text{in }E,\qquad
                       \pi_{10} B S_Z=0 .                         \tag{2}
$$
The first identity specifies the sign of $F_Z$. Its values belong to $H$ with one higher assigned count, and there are no explicit vectors in it.

To check (2) use the [differentiated loop identity](../coupled-nine/secondary.md#the-differential-of-the-first-loop) with one fewer metric argument. In the four-spinor variation the metric terms cancel. The remaining variations before the first loop are
$$
     -6\,\partial\omega\wedge[Q,Q,F,F]_4,\qquad
        \tfrac52\,\partial\omega\wedge[Q,Q,F,F,F,F]_6 ,
$$
with $\omega$ the operator value and the derivative on that whole value. Their signed contractions at zero additional vectors give $F_Z$. One extra transport in these contractions vanishes. The Jacobi terms vanish by the [formal contraction](jacobi.md#contraction-with-the-jacobi-tensor). The tree on the operator transport has at most two additional currents and the original exterior path. The top pure loop can have eight cycles only for the triple and then gives $C_4$ with seven currents. Its bracket keeps $C_4$ or gives a single triple with seven currents. At seven or fewer cycles its bracket has $L\le13$. This proves the first identity in the quotient.

For the second identity the two contractions of the metric completion cancel by exchange. Hold the operator coefficients fixed in the [second derivative](../second-contact.md). Both the direct theta and the theta on the variation with coefficients fixed have at most $5+4=9$ cycles. A cut on a current leaves fewer spectators. This bound permits arbitrary coefficient momentum. The variation with fixed coefficients differentiates the operator by transport, leaving the exterior path and all current slots. The other term in the composite is a contact on the first pure loop. Its skew cut gives at most nine cycles. Its tree can reach ten only from eight, where the fourth trace persists. This proves (2), also before specialization of the operators.

## A differential on independent coefficients

Use finite operator order bounds containing the actual sources, enlarged on earlier rows for the maps below. For an assigned coefficient $K$ let $I(K)$ evaluate the ordered operator on its spinors and skew arguments. Let $A$ in this paragraph denote the positive gauge map on operators, including its total sign in $d_S I(K)$. It acts on all the gauge slots, with none left as coefficient fields. In the respective $E_{23-i}$ of (1) take
$$
 \begin{aligned}
 M_5&=\{R\le14\}\cap\ker A,\\
 M_6&=(H+\{R\le14\})\cap A^{-1}M_5,\\
 M_7&=\{R\le14\}\cap A^{-1}M_6 .
 \end{aligned}                                                     \tag{3}
$$
These are point representations. The spans in (1) are point invariant, and $A$ intertwines point transport. In particular $H\subset M_6$.

Give independent fields $K_i$ with values in $M_i$ assigned counts $i=5,6,7$. In addition to ordinary covariant transport use
$$
 \nabla K_5=-A K_6,\qquad
 \nabla K_6=-A K_7-F_Z(K_Z),\qquad
 \nabla K_7=\nabla K_Z=0 .                                        \tag{4}
$$
In $F_Z$ all old metric slots and first jets are operator arguments. The coefficients depend only on the respective $K_Z$ and their jets. The exterior derivative of an operator value is natural, so $F_Z$ intertwines transport. Since $A^2=0$ and $A F_Z=0$, (4) squares to zero, including on all coefficient derivatives. The maps are triangular in the four labels. Thus with *independent* fields
$$
             I(K_5)+I(K_6)+I(K_7)+S_Z
$$
is closed in the quotient through eight vectors by (2) and (4). Its contact is zero there, for any ordinary lifts of the three point coefficients, by (1), the test on $H$ and (2). The lifts can be chosen linear-equivariantly at each derivative weight.

For specialization take the actual three rows of $S-d_SJ$, subtracting $S_Z(0)$ on the last. The actual identity $d_SS=-\beta V$ is homogeneous in the quotient by the [eight-cycle list](ten-pure.md#the-inhomogeneous-term). At five it gives $A K_5=0$. At six it gives $A K_6=-\nabla K_5$. At seven it gives $A K_7=-\nabla K_6-F_Z(K_Z)$. Thus these rows really belong to (3), and substitution commutes with the differential through seven. Any discrepancy from the two last fields in (4) starts at eight, including on their derivatives. This verifies the substitution without requiring an equation on the actual eighth row for arbitrary independent fields.

The [ordered primitive and its contact](ten-spin.md) use closure through eight **before** this substitution.
