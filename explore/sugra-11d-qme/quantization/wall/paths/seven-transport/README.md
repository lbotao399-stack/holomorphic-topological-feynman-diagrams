# Seven-vector transport at a point

Use the [point transport complex](../eleven-six/) of positive divergence-free vector fields on five variables. The tensor coefficient $S_w E$ carries the linear action, and all fields of order at least two act trivially on it. In the component testing against determinant power $N$ set
$$
      \lambda=(N-w_5,\ldots,N-w_1),\qquad n=\lambda_5 .
$$
The degree-seven cohomology vanishes for
$$
       6\le n\le\lambda_1\le12
       \qquad\text{or}\qquad
       \lambda=(7,7,7,5,5).                                      \tag{1}
$$
The [two-row argument](two.md) extends (1) to the full range $5\le n\le\lambda_1\le12$. The proof of (1) uses the action on just one momentum at a time. An extra unrestricted momentum in the final contraction requires a polynomial extension argument.

## Relative representatives and the contraction equations

At fixed weight all the spaces are finite dimensional. Split off the traceless linear fields $\mathfrak{sl}_5$. The usual reductive Lie algebra cohomology calculation in linear degree $a$ gives $H^a(\mathfrak{sl}_5)\otimes$ the invariant nonlinear cochains. Degrees one and two vanish. For $a\ge3$ at total degree seven there are at most four nonlinear arguments. Four horizontal momentum strips cannot supply the positive fifth row in (1). Thus it suffices to prove exactness on the relative complex. Its invariant nonlinear cochains extend by zero on linear insertions.

Write $Q$ and $L_3$ for the divergence-free homogeneous quadratic and cubic fields. Their dimensions are $5\cdot15-5=70$ and $5\cdot35-15=160$. The bracket maps $\Lambda^2 Q$ onto $L_3$ by [generation](../README.md#the-three-terms-in-total-degree-twenty-one). For a relative closed seven-cochain $C$ denote its restrictions to one, two and three initial quadratic arguments by $F(X),G(X,Y),H(X,Y,Z)$, respectively. Let $\mathcal L_X$ act on the remaining arguments, keeping the displayed insertions fixed.

If the restriction with one more quadratic vanishes, closure gives
$$
 \operatorname{Alt}\mathcal L_X G(Y,Z)=0
 \quad\text{on the kernel of}\quad
 X\wedge Y\wedge Z\longmapsto
 [X,Y]\otimes Z+[Y,Z]\otimes X+[Z,X]\otimes Y .                    \tag{2}
$$
Here the condition for $G$ is $H=0$, and $\operatorname{Alt}$ sums the three cyclic placements. This follows by evaluating $dC$ on three quadratics, where brackets between remaining arguments leave all three insertions. With $G=0$, the analogous equation for $F$ is
$$
               \mathcal L_X F(Y)-\mathcal L_Y F(X)=0
             \quad\text{on }\ker(\Lambda^2Q\to L_3).                \tag{3}
$$
For $H$ the same rule uses the alternating sum on four quadratics and the map to $L_3\otimes\Lambda^2 Q$. We only use that rule on tuples for which the fourfold restriction vanishes identically.

We use the [frame coordinates and differentiation formula](../eleven-six/#a-quadratic-with-triangular-action). In particular the auxiliary vectors have Young symmetry $\lambda-(n^5)$, and exponent $n$ multiplies the determinant. At a momentum frame, write $f_r$ for the basis label of the polarization of row $r$, with $f_r\ne r$. The matrix unit $R_{ij}$ replaces vector label $j$ by $i$ and covector label $i$ by $j$ with minus sign. It includes the determinant contribution and acts on the fixed field arguments as well. Acting by $X=z^j z^k e_i$ uses, up to the common sign of the Lie action,
$$
   (R_{ij}R_{ik}-\delta^j{}_i R_{ik})
     -\sum_{\substack{r:f_r=j\\\text{momentum slots}}}
           R_{rk}\big|_{f_r=i}
     -\sum_{\substack{r:f_r=k\\\text{momentum slots}}}
           R_{rj}\big|_{f_r=i}.                                   \tag{4}
$$
Apply substitutions before the matrix units. The five pure diagonal monomials and the forbidden polarization components are set to zero at final evaluation only, after expanding the [divergence corrections](../vectors/#coordinates-on-five-momenta).

## Three insertions at four momenta

Put the four remaining independent momenta equal to $e^1,\ldots,e^4$. Call these four directions horizontal. Three quadratics supply at most six fifth covectors, so $H=0$ for $n>6$. For $n=6$ all polarization and auxiliary labels must be horizontal and the insertions have to be distinct members of
$$
                      Y_j=(z^5)^2 e_j,\qquad j=1,2,3,4 .
$$
Let $i$ be the missing horizontal label, and $t$ the desired output polarization label $f_i\ne i$. Insert also $X=z^i z^5 e_t$. All four fields commute. Their fourfold restriction vanishes identically since the three squares use a common horizontal strip, the remaining three momenta give three more strips and $X$ supplies at most two extra boxes.

Use the four-argument version of (2) with $f_i$ temporarily replaced by $5$. In the $X$ action the correction at row $i$ restores $f_i=t$ with coefficient $-\mu_i$, where $\mu_i$ is $n$ plus the number of labels $i$ in the desired ordinary and auxiliary vectors. All other nonzero terms from this action use fewer labels $i$. Indeed the Hessian changes an $i$ to $t$, and the other corrections already replace a horizontal $i$ by $t$. None of the three squares has output $i$. In a $Y_j$ action the Hessian cannot use the single vertical label twice, and $j\ne i$ prevents it acting on the lower $i$ of $X$. Only the correction at row $i$ can change that lower label to $5$. To avoid repeated squares this requires $j=t$, and the contribution is the same desired entry with coefficient of magnitude two. Since $\mu_i\ge6$, induction on the number of labels $i$ gives $H=0$. All shears used here change only the first four rows, with the fifth completing row fixed.

For the exceptional shape in (1) use determinant exponent seven and two symmetric-in-the-pair alternating forms $D,D'$ as in the [five-momentum calculation](../vectors/#coordinates-on-five-momenta). This contains the desired type as a direct summand. Each form can supply at most one fifth covector. Let the charge of a quadratic be its number of fifth covectors minus its number of fifth vector labels. In the corrected quadratic basis four elements have charge two and sixteen have charge one. The allowed triples have either three squares and one net fifth covector from $D,D'$ and the polarizations, or two squares and one charge-one field with both forms carrying a fifth covector and all polarizations horizontal.

The determinant sign cancels the alternation sign on permuting the four momenta. The [signed orbit calculation](triples.cpp) has 3733 entries, with signs from the alternating forms and the three inserted quadratics. For fourfold tests take at least two squares. They use a common strip, and the other two quadratics have at most four extra boxes beside this strip and the three remaining momentum strips. As $4<5$, every such fourfold restriction vanishes. The [1190 integer relations](triples.py) kill the bracket sum in $L_3\otimes\Lambda^2 Q$. Formula (4) on the four moving rows has rank at least 3181 on these tests. Thus the remaining dimension is at most $3733-3181=552$.

These 552 dimensions are boundaries. Take an alternating primitive of degree six supported on a cubic, a quadratic and four fields of order at least five. At the frame choose the coefficient of $(z^5)^3 e_u$ in the cubic and $(z^5)^2 e_v$ in the quadratic for horizontal $u,v$. Use horizontal polarizations and one fifth covector in each of $D,D'$. All such horizontal arrays invariant under simultaneous four-label permutations are allowed. To see polynomiality complete the first four momenta by any last row of $B$. Each of the five lower fifth indices gives the last column of $B^{-1}$, and each $D_{j5}$ after transformation gives a two-column minor of $B^{-1}$. After multiplying by $(\det B)^7$, the five columns and the two complementary minors have no denominator and involve only the first four rows. Each of the five columns supplies all four momenta. Thus the high slots have order at least five. Alternating over placements with the cubic and quadratic distinguished gives the stated primitive.

For a permutation $\pi$ of four letters write $f(\pi)$ for its number of fixed points and $b(\pi)$ for its number of two-cycles. The number of arrays is
$$
 \frac1{24}\sum_{\substack{\pi\in S_4\\\mathrm{counting}}}
 f(\pi)^2\left(\frac{f(\pi)(f(\pi)+1)}2+b(\pi)\right)
 \prod_{\substack{c\\\mathrm{cycles\ of\ }\pi}}
       (f(\pi^{|c|})-1)=552.
$$
The two output labels give $f^2$, the unordered form labels give the middle factor and each cycle of polarizations must avoid its own row. The identity contributes 12960 before division, the six transpositions contribute $6\cdot48$, and all other terms vanish. The triple restriction of the boundary detects every entry. Choose a horizontal $a$ different from $u,v$ and test on $Y_a,Y_v,z^a z^5 e_u$. The only nonzero bracket of these three is $[Y_a,z^a z^5 e_u]=(z^5)^3e_u$. All terms retaining two quadratics in the primitive vanish. This proves injectivity of the 552 entries. By the rank bound every $H$ can be removed. Projection onto the specified coefficient summand commutes with the differential.

## Ordered five-momentum calculation

For independent momenta let $B$ have these five rows. We initially allow arbitrary ordered arrays. For each vector argument use $Bu_r$, and for each fixed field $Y$ use $BY(B^{-1}z)$. Every array with a total of $s$ fixed lower field indices defines a polynomial if $n\ge s$, with each momentum of order at least $n-s$. Later a sixth argument held at fixed Taylor order will give a rational symbol on this chart.

Filter the equation by the degree $m$ of the fifth momentum, lowest first. At the frame this degree is
$$
    m=d+\sum_{\substack{Y\\\text{inserted fields}}}\mathrm{wt}(Y),
 \qquad
    \mathrm{wt}(z^j z^k e_i)=\delta^i{}_5-\delta^j{}_5-\delta^k{}_5 ,
                                                                    \tag{5}
$$
with the same rule for cubics. Here $d$ is the determinant exponent plus the fifth weight of all ordinary and auxiliary arguments, including any frozen extra Taylor field, excluding the inserted fields. The active $f_5$ is horizontal. For fixed $m$ take $d$ largest first.

Each term in (4) decreases the order of one momentum by one. In the equation at order $m-1$ only the action on row five can see the current order $m$ once all lower orders have been removed. Its Hessian has $i=5$ and its corrections have $r=5$. Among these terms, $R_{5j}$ for $j\ne5$ acting on an ordinary or auxiliary label increases the input $d$ and has already been handled. The same holds on a frozen Taylor argument, including the replacement of a lower $5$ by $j$. Any change of the active polarization to $5$ stays forbidden. The remaining $R_{55}$ on these arguments is the scalar $d$. Thus at each step the other labels are frozen and (4) acts on only
$$
          f_5\in\{1,2,3,4\},\qquad
          \text{the inserted field labels},\qquad d .
$$
This filtration can equally be taken on weight spaces of the coefficient tensors. Their Young projections and divergence kernels are preserved by the matrix units. Write $D_X$ for the resulting leading action.

Both compatibility calculations below respect (5). An incoming action on order $m+1$ gives order $m$ for the active row and only higher orders for the other rows. A term factoring through the bracket preserves order, since the bracket adds the two weights. In this term take its primitive array at order $m$ itself. At the same output order any extra action on ordinary labels only gives smaller $d$. Consequently one can subtract solutions of the leading equations in the indicated order. There are finitely many weights. The leading matrices split by $m$ because all bracket relations used are homogeneous, so a solution may always be chosen in the required order. Ordered Lie actions satisfy the compatibility equations before taking the leading terms, by the Lie bracket identity. This makes each subtraction legitimate on the remaining equations.

## Removing the double contraction

At this step $5\le d\le16$ because four other polarizations can supply a fifth label and the coefficient contributes between $n$ and $\lambda_1$. There are $4\binom{70}2=9660$ ordered coordinates for the leading $G$. The incoming map is
$$
          (U,V)\longmapsto
          D_X U(Y)-D_Y U(X)+V([X,Y]),                             \tag{6}
$$
where $U$ takes one quadratic and $V$ one cubic, with $4(70+160)=920$ coordinates in all. The [leading matrix](ordered.cpp) has incoming rank at least 916 for every $d$ in this interval. The [integer relations](relations.py) test (2) on triples of quadratics. Stacking (2) with the 916 coordinate equations selecting independent incoming rows gives rank 9660. The compositions with (6) are checked over the integers. Hence (6) exhausts all solutions.

The filtration lifts this result to the ordered frame with $\mathcal L$ in place of $D$. Average $U,V$ with the alternating sign on the five remaining slots, which preserves the equation. The symbols are polynomial by the determinant bound with $s=2,3$ respectively. In $U$ every remaining field has order at least $n-2\ge3$. Thus a relative six-cochain $P$ with $P(Y,-)=U(Y)$ on quadratics is defined by alternating the distinguished quadratic placement and taking zero when there is no quadratic. The double contraction of $dP$ is
$$
            \mathcal L_X U(Y)-\mathcal L_Y U(X)-P([X,Y],-).
$$
For $C-dP$ the entire remaining double contraction therefore factors through the bracket. Write it $V'([X,Y],-)$.

Two finite bracket tests ensure this operation extends to an actual cochain on cubic arguments. First, $V'([X,Y],Z,-)$ must be alternating on the three quadratics. The [bracket calculation](ordered.cpp) gives
$$
 \begin{split}
  \operatorname{span}\{X\otimes[Y,Z]+Y\otimes[X,Z]\}&=Q\otimes L_3,
             &\dim&=11200,\\
  \operatorname{span}\{[X,Y][Z,W]-[X,Z][Y,W]+[X,W][Y,Z]\}
          &=\operatorname{Sym}^2L_3, &\dim&=12880 .
 \end{split}                                                       \tag{7}
$$
Products in the second line are symmetric. The first equality gives $V'(L_3,Q,-)=0$. This is needed even when a cubic slot can occur in $U$. The second equality applies to closure on four quadratics. Terms retaining three or more quadratics now vanish. The other six terms pair the symmetric part of $V'$ in two cubic slots with the second line of (7). Thus $V'$ is alternating between its distinguished cubic and any further cubic argument. Linear insertions vanish by relativity and bracket surjectivity.

Define a six-cochain on homogeneous inputs by moving any cubic to the first position with the alternating sign and using $-V'$ there, with value zero if no cubic occurs. The preceding antisymmetry makes the choice immaterial. It vanishes on quadratics, so its boundary has double contraction $V'([X,Y],-)$. Subtraction gives $G=0$.

## Removing the single contraction

There are now six remaining momentum slots. In each, $F(X)$ has order at least three by the vanishing of linear and quadratic insertions. Extend the symbols by zero on constants. Equation (3) holds on **full** vector jets in those slots, since a quadratic bracket raises Taylor order by one and cannot send a constant into order three. In this argument the Lie actions are on ordered arrays of full fields with no projection at order zero.

Take the top degree $k$ of the sixth momentum. At that degree the action on the sixth slot drops out, leaving (3) on a five-momentum frame with one frozen order-$k$ field argument. This extra argument transforms as $BY(B^{-1}z)$ and can lower $d$ in (5). We retain the condition $m\ge3$ on the fifth momentum. Since the inserted quadratic has weight at most one,
$$
                      2\le d\le \lambda_1+5\le17 .
$$
The leading test for (3) asks that $D_X F(Y)-D_Y F(X)$ factor through $[X,Y]$. It has $4\cdot70$ unknown entries for $F$ and $4\cdot160$ for the cubic value. Set the entries with $d+\mathrm{wt}(Y)<3$ to zero. For $d=2,3$ the [matrix](ordered.cpp) has rank 920. For $4\le d\le17$ the incoming map $T\mapsto D_X T$ has rank four. Its entries have fifth order $d-1$, hence satisfy the retained condition. Its image obeys the bracket equations by the leading Lie identity. Stacking the four independent coordinate rows with the equations gives rank 920. Thus $F$ is the action on an ordered array $T$ with fifth order at least four.

At this fixed $k$ the lifted array $T$ is a priori rational with denominators powers of $\det B$. We show that
$$
                \mathcal L_X^{(1,\ldots,5)}T=F(X)_{k}             \tag{8}
$$
forces polynomiality. Work on the product of the incidence varieties $p_r(u_r)=0$ of the five slots. Each hypersurface is smooth off $p_r=u_r=0$ and normal by the complete intersection criterion. Their product is normal as well. Off $p_r=0$ the polarizations form vector bundles, and the determinant divisor has a dense irreducible smooth locus where the rows have rank four. The omitted loci $p_r=0$ have codimension four in incidence, so the determinant has just this one prime divisor, with multiplicity one.

Suppose there is a pole of order $s>0$ along it. At a generic point write $\operatorname{adj} B=v c^{\mathsf T}$ with $Bv=0$ and $c^{\mathsf T}B=0$. By the [momentum differentiation formula](../vectors/#differentiating-the-test), the coefficient of pole order $s+2$ on the left of (8) is, up to sign, the leading coefficient of $T$ multiplied by
$$
             s(s+1)\left(\sum_{\substack{r=1,\ldots,5\\
                                 \text{momentum rows}}}
                           c_r^2 p_r\right)(X(v)).                 \tag{9}
$$
Indeed only the two derivatives of the determinant denominator contribute. Polarization corrections involve at most one derivative. The differential descends to incidence since the terms from differentiating $p_r(u_r)$ cancel for divergence-free $X$. The covector in parentheses is generically nonzero, since $(c_r^2)$ is generically not in the line spanned by $c$. Take $X(z)=\ell(z)^2 u$ with $\ell(v)=1$, $\ell(u)=0$ and the covector nonzero on $u$. Such $u$ can be chosen since the covector vanishes on $v$. This contradicts (8). Normality now implies polynomiality, coefficient by coefficient in the sixth Taylor field. The fifth order bound is unchanged.

Subtract the action on all six slots of this polynomial $T$. Equation (3) is preserved by the Lie action. The only newly produced term comes from the sixth slot and has sixth order $k-1$ while its fifth order is at least four. The other preexisting terms still have fifth order at least three. Descend to $k=0$, where the sixth action on an order-zero coefficient vanishes. This gives an ordered polynomial primitive with $\mathcal L_X T=F(X)$ on all six slots. Alternate it over those slots.

It remains to check its low Taylor orders after alternation. Freeze one argument to the constant $e_s$. For distinct $i,l$ avoiding $s$ put
$$
             X=z^i z^l e_l-\tfrac12(z^i)^2 e_i .
$$
It commutes with $e_s$, and $F(X)$ vanishes on the constant. At the five-momentum frame the array $T(e_s,-)$ is therefore annihilated by the [triangular operator](../eleven-six/#a-quadratic-with-triangular-action). The extra vector $e_s$ is fixed by all matrix units here because the replaced labels are $i,l$. The diagonal entries are
$$
          -\tfrac12\mu_i(\mu_i-1)-\mathbf1_{\{f_i=l\}}\mu_i ,
                \qquad \mu_i\ge n ,
$$
so $T(e_s,-)=0$ there for every $s$ and every polarization. Covariance gives vanishing on all constants. Evaluating $\mathcal L_X T=F(X)$ successively with one constant, linear and quadratic argument shows that $T$ vanishes on $[Q,\mathrm{constants}]$, $[Q,\mathfrak{sl}_5]$ and $[Q,Q]$. These span the linear, quadratic and cubic fields by irreducibility and nonzero brackets. Thus $T$ restricts to a relative primitive with $\iota_X dT=\mathcal L_X T$ on quadratics. Subtracting $dT$ kills $F$. The resulting cocycle has zero contraction on linear and quadratic fields, and hence on every positive field by Cartan's formula and generation. This proves (1).

## Replay

Run the [script](replay.sh) with Python 3.10 or later and a C++17 compiler and compare its output with the [log](replay.log). Each quadratic is doubled to clear denominators. Cubic coordinates omit $e_i(z^i)^2 z^j$ for $i\le j$, whose divergences supply the fifteen distinct quadratic monomials. All retained relations for (2) and the four-argument test are verified over the integers. The [modular elimination](rank.hpp) uses both 1009 and 1013. Incoming rows are selected by ordinary elimination. Sparse outgoing elimination may discard expensive rows and only supplies lower bounds over the rationals. Upper bounds follow from the explicit incoming maps. For the integer compositions of the leading double test, each triple relation has at most eight terms of magnitude at most 100. Each action expands into at most two successive matrix units with scalar at most 17 and at most six inserted labels. Even the sum of absolute products is bounded by
$$
          8\cdot100\cdot3\cdot 3^3\cdot 26^2
                    \cdot 3^2\cdot 3\cdot26^2 < 2^{63}.
$$
