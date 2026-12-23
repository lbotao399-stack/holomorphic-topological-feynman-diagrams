# A repeated root off the distinguished line at order seven

At $F_0=0$ use the [orbit of map rank three and transverse rank three](three-chart.md), with
$$
 F_1=dz\wedge dq,\qquad q=((x^1)^2+(x^2)^2+(x^3)^2)/2,\qquad
 F_2|_{\ker F_1}=(ay^2+bzy+cz^2)\,dz\wedge dy .
$$
For the same physical choice through order six the seventh obstruction admits a lift supported on $a=b=0$ along this orbit. The coefficient $c$ and all the other Taylor coefficients are unrestricted there. We prove the assertion with both support changes.

## Passing to discriminant support

Use the [lift $y_2$](three-physical.md#changing-the-supported-lift) on the orbit with $\Delta_9 y_2=0$, where $\Delta_9$ extracts the ninth primitive of the linear frame. Its restriction to $b^2-4ac\ne0$ vanishes. Lift it to a class with additional support in $b^2-4ac=0$ by the exact sequence of supports. If this lift is $v$, replace it by
$$
                       v-M_9\Delta_9v .
$$
The [frame form](three-physical.md#two-closed-frame-forms) giving $M_9$ is defined before restricting the second jet. Thus this replacement maps to $y_2$ on forgetting the new support, and $\Delta_9$ kills it by $\Delta_9^2=0$ and $\Delta_9 M_9+M_9\Delta_9=1$. The difference is a connecting class from the simple-root open. That open is the entire complement of the new closed support **within** the previous global support, so its boundary changes the global lift and has precisely the desired restriction by naturality. No extension of a primitive across the boundary of the orbit is required.

On $a\ne0$ use the shear $z\partial_y$ to set $b=0$ and the determinant-one weights $(1,-1,-2)$ on $(x,y,z)$ to set $a=1$. Their respective nonzero derivatives are $2a,-5a$. This puts the support at $c=0$. As in the [simple-root frame](three-chart.md#the-root-cover) there are three free shifts of $y$ by the $x$ coordinates. The remaining group is $SO_3\times\mu_5$, where $\mu_5$ consists of the fifth roots of unity. All choices of normalization are included by this group. There is no choice of a second root.

By the [absolute frame projection](../mixed-frame-image.md#an-intrinsic-projection), the group factors are exterior in degrees $5,7,9$, with the fixed frame cohomology as coefficients. Pullback of $M_9$ is multiplication by the ninth generator, as the new frame refines the same three-square frame. Since $\Delta_9$ kills the chosen lift, it suffices to test the components without that generator. Indeed all components containing it are read by first applying $\Delta_9$ and then extracting the other factors. Thus the required frame degrees are
$$
                              h=0,5,7,12.
$$

## Linear pairs

The central jet is $F=dz\wedge dR$ with $R=q+y^3/3$. Use the scalar coefficients of [the three-square lift](../odd/regular.md#the-scalar-differential). In $R=q+H(z,y)$ the commuting coordinate $Y_{v,w}$ is the coefficient of $z^v y^w$ in $H$, $w\ge1$. The exterior coordinates $A_{v,s},D_{v,s}$ read the $z$ and $y$ components of the vector at $y=0$ on $z^v q^s$. Here $v,s\ge0$.

Remove the sixteen formal orbit coordinates and the two normalizations with their differentials. The remaining support has ten constant coordinates, twenty-two independent first-jet normals, $Y_{1,1},Y_{0,2}$ and $Y_{2,1}$. For the last three take the actual coefficients on the plane in the adapted frame. At the first jet the first two are read as $Y_{1,1},2Y_{0,2}$. At the second jet the constraints and support are $3Y_{0,3}=1,2Y_{1,2}=0,Y_{2,1}=0$.

Use the [supported pair contraction](../mixed-support.md#the-supported-pairs-at-the-fixed-representative). The three $dz\wedge dx^i$ constants and $Y_{0,2}$ pair with the three $x$ translations and $D_{0,0}$, respectively. The $y$ derivative of $y^3/3$ is $y^2$. Six linear fields, including the rotations in the absolute calculation, pair with the six remaining nonscalar constants. Twenty-two quadratic fields pair with the independent first-jet normals. The block for these last fields includes the product of the constant and second jets. Modulo the constant ideal its invertible linear part is unchanged. The restriction of $\mathcal L_{X_2}F_1$ to the plane is zero for any quadratic vector $X_2$. The translation block on $Y_{0,2}$ has no $z$ translation at the center because $b=0$. The same argument as for [the adjacent chart](adjacent.md#support-and-elimination-of-pairs) therefore works along the entire reduced support. The residues set both members of each pair to zero in the remaining differential.

Give $x,y,z$ spatial weights $3,2,Z$ for rational $3/2<Z<2$. Subtract $(11+Z)/2$ on two-forms. For total cochain degree $d$ use the effective weight
$$
                         w-\mu d,\qquad \mu=(1+Z)/2,
$$
where $w$ is the resulting spatial weight. Both central terms have effective weight zero. The differential lowers the weight by $\mu$. On the remaining row the three commuting poles $Y_{0,1},Y_{1,1},Y_{2,1}$ have generator weights $-4,Z-4,2Z-4$, all strictly negative. Every remaining second-jet coefficient contains an $x$ coordinate or differential and has effective weight at least $2Z-3>0$. Higher form coefficients have weight at least $3Z-4>0$. Only finitely many exterior letters have nonpositive weight. Thus at fixed effective weight the signed length filtration in deviations, including Laurent powers, is finite. Formal orbit coordinates have already been contracted. The filtration by the signed count in the supported pairs terminates separately from the lowest count of each input at count zero.

At the length-preserving step the scalar calculation is exact also for $H=y^3/3$. Here are details on the reduction. For the adjoint at $q$ use the [linear splitting](../../curvature-coupling/fourth-order/pencils/RANK3.md#linear-homology-at-lt0), retaining the translations, scalar first jets and the two linear directions for the last frame constraints before removing their pairs. The nonscalar complement and the complementary scalar forms with their vector mates are ordinary contractible pairs after the displayed low pairs are separated. Adding $y^3/3$ raises Taylor order by one relative to $q$ in both adjoint maps. A homotopy for a complementary pair inverts the $q$ map, so iterating this correction strictly increases Taylor order on fields. On each shifted homogeneous linear block the process is finite since all spatial coordinates have positive weight. Equivalently one imposes the vanishing of the complementary form coordinates and their differentials, solving in Taylor order. This leaves exactly the [scalar recursion](../odd/regular.md#the-scalar-differential), which solves those equations on rotation scalars, with the two low normalizations and the translation constraint imposed. The supported scalar coordinates can be kept in the splitting. Their form representatives are actual $dz\wedge d(z^v y^w)$ variations, and their linear differentials vanish on the slice. For $Y_{2,1}$ this uses $b=c=0$ and the vanishing on the plane of the quadratic vector variation of $F_1$.

In that recursion $D_{v,s}$ acts at the center into $Y_{v,3s+2}$, and $A_{v+1,s}$ into $Y_{v,3s+3}$. For the first, the initial $q^s$ term in the $y$ component propagates to its constant term by integrating positive multiples of $y^2$ down the recursion. For the second, the integral of $\partial_z(z^{v+1}R^s)$ from $0$ to $H$ is nonzero and all other contributions have the same sign. The three low pairs $(D_{0,0},Y_{0,2})$, $(D_{1,0},Y_{1,2})$, $(A_{1,0},Y_{0,3})$ were already taken. The only unpaired letters are
$$
      Y_{i,3j+1},\quad A_{0,s},\qquad i,j,s\ge0 .
$$
The first three $j=0$ coordinates, $i=0,1,2$, have strictly negative powers. All others have ordinary polynomial or exterior powers.

## The first nonlinear differential

Write $D_s$ here for the action of $R^s\partial_z$ on the coefficient functions, without the cochain minus sign. In the scalar recursion vary $H$ by $z^{i+1}y^{3j+1}$. At the center $R^s\partial_z$ commutes with $R^t\partial_z$ for every $t$. The form representatives wedge to zero. The differential increasing signed length by one is given by the following equations, with scalar coefficients $q_s(j)$ computed below.
$$
 D A_{0,s}=0,\qquad
 D Y_{i,3r+1}=-\sum_{\substack{0\le s\le r\\\text{vector powers}}}
                  A_{0,s}D_sY_{i,3r+1},\qquad
 D_s Y_{i,3(j+s)+1}=(i+1)q_s(j)Y_{i+1,3j+1}.
$$
This formula cuts off at $s=r$ and extends to the poles by differentiation. To compute the number $q_s(j)$, write the first variation of the $q^k$ coefficient of the $y$ component of the lift, for $0\le k<s$, as
$$
    (i+1)z^i\,3^{1-s+k} y^{3(s-k+j)-1} B_k .
$$
Equation (2) of [the scalar recursion](../odd/regular.md#the-scalar-differential) and its divergence equation give
$$
 B_s=0,\qquad
 B_k=\frac{(s-k)\binom{s}{k}/(2k+2)+3(2k+3)B_{k+1}/2}{3(s-k+j)-1},
 \qquad q_s(j)=3^{-s}(1+3B_0).
$$
In particular $q_0(j)=1$. These are the induced coefficients on linear cohomology. The complementary vector correction just used removes the complementary form components. All additional second-order changes in the removed coordinates enter by linear boundaries. No scalar $Y_{i,3j+1}$ is the image of a removed vector at linear order. The calculation applies to the actual Laurent factors because the chosen supported coefficients themselves are kept. The paired residues carry no further term.

Commutation gives $q_s(j)q_1(j+s)=q_1(j)q_s(j+1)$. This also follows from the square of the induced differential on the regular generators. Since the recursion gives $q_s(j)\to3^{-s}$ as $j\to\infty$ for fixed $s$, the ratio to the product of successive $q_1$ values is one. Thus
$$
 q_s(j)=\prod_{r=j}^{j+s-1}\frac{6r+7}{3(6r+4)}.
$$

## Two simultaneous degrees

Let $n$ count exterior letters, $N$ count commuting letters with signed multiplicity, $I$ total the first indices $i$ with their signs, and $J$ total the second indices $j$ and the powers $s$. The compensated weights of $Y_{i,3j+1}$ and $A_{0,s}$ are $iZ+6j-4$ and $6s-Z-\mu$. The four translation residues contribute $-8\mu$, the twenty-eight other pair residues zero and the three remaining support shifts $-3\mu$. At principal weight $5T$ the spatial weight is $(11+Z)T/2$ by determinant-one invariance. Indeed the spatial scalings preserve the normalized center after compensation, commute with rotations and act by conjugation on the frame, trivially on group cohomology. Apply both characters on this same chart. At total degree $d=T+12$,
$$
 \begin{aligned}
 Z(I-n)+6J-4N-\mu n
    &=(11+Z)T/2-\mu(d-h-11)=5T+(h-1)\mu,\\
 2(I-n)&=h+n-1,\qquad 4(3J-2N)=10T+h+n-1 .
 \end{aligned}
$$
In particular the two equations hold simultaneously, since the weights are affine functions of $Z$ and the differential is homogeneous for both. Put $W=I-n+3J-2N$. The differential preserves $W,J,N$ separately. At $T=11$ this requires
$$
 W=\frac{107+3h+3n}{4},\qquad n+h=3\bmod4 .
$$
The fifth-root condition $N-4J+W=0\bmod5$ follows. On the page of this differential there is no fixed exterior count beyond the constraints just derived. The incoming and outgoing tests use the same $W,J,N$ and exterior counts $n-1,n+1$.

## Replacing the last supported coordinate

In this calculation use $p,m\ge1$ for pole orders in $Y_{0,1},Y_{1,1}$ and write $c=Y_{2,1}$. At $n=0$ the highest pole in $c$ gives under $D_0$ one extra pole with coefficient a nonzero multiple of $Y_{3,1}$ times its leading coefficient. Multiplication by this polynomial variable is injective. No $n=1$ passes the congruence for the stated $h$.

For $n\ge2$ use the short exact sequence of the **displayed homogeneous differential** with $c$ regular, inverted and then strictly negative. The other two coordinates keep strictly negative powers throughout. For fixed $W,J,N$ these complexes are finite. The first two poles cost two and one, the exterior translation has weight $-1$ and the sole zero-weight letter $c$ has exponent determined by $N$. With $c$ inverted the pair
$$
                  Y_{1,1},\quad DY_{1,1}=-2c A_{0,0}
$$
leaves just its simple residue. All the remaining exterior letters then pair with the ordinary coordinates $Y_{1,3s+1}$, $s\ge1$. Their differentials are triangular in $A_{0,r}$ for $1\le r\le s$, with diagonal $-2q_s(0)c$. Indeed $D Y_{0,1}=-Y_{1,1}A_{0,0}$ and $Dc=-3Y_{3,1}A_{0,0}$ vanish after the residue. For the infinite list one can take finite increasing $j$ bounds and use the ordinary pair changes at each bound. Contraction of the positive total pair count commutes with the differential at the preserving step. The remaining coefficients are commuting. Hence the inverted cohomology has only exterior count one. The exact sequence injects the required cohomology at count $n$ into the regular calculation at $n+1$, with the same $W,J,N$. This is a statement with the Laurent shift suppressed and exterior count as the grading.

Eliminate the translation in the regular calculation by quotienting out all words without $A_{0,0}$ and their differentials. These form an acyclic subcomplex. Indeed the highest pole $m$ in $Y_{1,1}$ gives under the translation a new pole $m+1$ with coefficient $2mc A_{0,0}$ times the previous coefficient. The multiplier $c$ is injective. This gives both injectivity of the differentials on the indicated words and independence from the words without $A_{0,0}$. After stripping the compulsory $A_{0,0}$ the remaining basis is
$$
       Y_{0,1}^{-p}Y_{1,1}^{-m}c^t F,\qquad
       t\ge0,\quad t=0\text{ if }m>1 ,
$$
where $F$ uses positive weights $i+3j-2$ for $Y_{i,3j+1}$ and $3s-1$ for $A_{0,s}$, $s\ge1$. The leading coefficient just computed gives uniqueness by decreasing pole order. The residual differential uses the $D_s$ for $s\ge1$ up to common sign. When $m>1$ reduce its $c$ term by
$$
 Y_{0,1}^{-p}Y_{1,1}^{-m}c F
 \longmapsto
 \frac{Y_{0,1}^{-p}Y_{1,1}^{1-m}D_0 F
       -pY_{0,1}^{-p-1}Y_{1,1}^{2-m}F}{2(m-1)} .
$$
This is the translation differential on the pole of order $m-1$. Nonnegative powers in either pole are discarded. Only a single reduction can be required since $D_0$ preserves the positive-weight polynomial ring.

## Finite exactness

At a highest $c$ power $t\ge1$ only $m=1$ occurs. The part raising $t$ is, up to sign,
$$
            2c\sum_{\substack{s\ge1\\\text{vector powers}}}
                     q_s(0) A_{0,s}\frac{\partial}{\partial Y_{1,3s+1}} .
$$
There is no contribution to that power increase from reducing an $m>1$ word. For a cocycle the highest coefficient is closed under the displayed polynomial de Rham operator with $c$ stripped. Replace each exterior letter by the corresponding $Y_{1,3s+1}/(2q_s(0))$ as an odd derivation and divide by total degree in these pairs. This is a contraction since $n>0$ after stripping the translation. Multiplying the primitive by $c^{t-1}$ and using the full reduced differential eliminates that coefficient. Repetition gives a representative at $t=0$. Only the bound on possible blocks is taken from this step. Inside each retained block all powers $t$ are included.

The weight after stripping the translation is $W+1$. At $t=0$ the two poles cost $2p+m\ge3$, and the least exterior cost is $n(3n+1)/2$. The positive commuting letters each cost at least one. Consequently
$$
 \frac{n(3n+1)}2+2\le W,\qquad
 -W-1\le N\le W-4-\frac{n(3n+1)}2,\qquad
 \frac{n(n+1)}2\le J\le W-2 .
$$
The first bound excludes $n\ge6$. At fixed $W,J,N$ all remaining powers, including $t$, are bounded. In particular if $F$ has commuting length $k$, the exponent is $t=N-k+p+m$.

The [two modular eliminations](cusp.cpp) give the following totals. Ranks are added over separate $(J,N)$ blocks.
$$
 \begin{array}{c|r|r|r|r|r|r|r}
 h&n&W&3J-2N&\text{blocks}&\text{middle}&\text{incoming}&\text{outgoing}\\\hline
 0&3&29&28&6&783&782&1\\
 5&2&32&29&11&45781&42390&3391\\
 7&4&35&30&2&75&75&0\\
 12&3&38&31&9&49917&49404&513
 \end{array}
$$
Both [1009](cusp1009.log) and [1013](cusp1013.log) give zero consecutive products and exhaust each middle dimension. After selecting the outgoing pivots the incoming rank is bounded below using the complementary rows. This suffices since the matrices form a complex over the rationals and the denominators are units at both primes. The [independent character computation](cusp.py) expands each symmetric and exterior factor, solves for $t$ without a cutoff, and checks [all three dimensions](cusp.log) in every block. It also checks the expanded recursion against the rational product formula. Run `bash cusp.sh` here.

The page vanishes in every required degree. Finiteness of the signed length filtration therefore proves vanishing for the full fixed-frame test. The frame and support arguments above give the global lift excluding $a\ne0$ together with the simple-root open. The next test on this orbit is $a=b=0,\ c\ne0$.
