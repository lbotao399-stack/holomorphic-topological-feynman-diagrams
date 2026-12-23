# Stabilizer of a nonzero fourth trace

Here is a second calculation of the local two-vector group with three or more fourth traces. It works before the physical permutation projection. The coefficient contains all jets of one closed four-form $C_4=\iota_Y\Omega$, with $Y$ divergence-free and $\Omega$ the volume in five coordinates. Write $\mathfrak n$ for the nonlinear divergence-free algebra. For polynomial functions of the jets of $Y$, count the Taylor order of every occurrence of $Y$ and count an algebra slot of Taylor order $m$ with weight $m-1$. In total weight $k$,
$$
                  H^i(\mathfrak n,\mathcal O(JY))_k=0
                  \qquad (0\le i\le2,\ k>i),
$$
where $\mathcal O(JY)$ denotes those polynomial functions, with the action dual to the vector bracket. Arbitrary homogeneous degrees in $Y$ are allowed. Passive tensors with trivial nonlinear action can be included.

## Passage to the stabilizer

Take $c=Y(0)\ne0$ as in the [one-vector calculation](sections.md#straightening-a-fourth-trace). The action with $c$ fixed is transitive on the higher jets. At weight $k$ keep $Y$ through order $k$ and the acting algebra through Lie weight $k$. They give a finite affine space and a unipotent group. On any chart $c^i\ne0$ the successive right inverses to $\partial_c$ in that calculation give a polynomial choice of a group element carrying the constant to the given jet. This choice respects scaling by Taylor order, since the correction to an order-$m$ jet has Lie weight $m$.

The action cochains on that affine space compute the trivial-coefficient cohomology of its stabilizer at the constant. Indeed pull back to the acting group, so they are differential forms invariant by right translation by the stabilizer. Trivialize the group as the affine space times the stabilizer using the polynomial section. The differential is the tensor product differential on polynomial forms of the affine space and right-invariant forms of the stabilizer. Contract the first factor by radial integration. This preserves weight with $c$ fixed. The stabilizer is
$$
 \{\text{divergence-free fields in four variables of order at least two}\}
 \ltimes
 \{\text{functions in four variables of order at least two}\}.
$$
The functions act as vertical fields and form an abelian ideal. Both factors have the same Lie weight rule. Truncation changes no trivial-coefficient calculation in weight $k$.

The stabilizer is generated in weight one by [the same calculation](sections.md#straightening-a-fourth-trace). We prove below that its trivial-coefficient second cohomology vanishes above weight two. Thus in each required weight all groups in degrees up to the tested one vanish on every chart and intersection. Taking the Čech total complex gives vanishing on $c\ne0$. The complement has codimension five and the cochain terms are free over the polynomial ring in $c$ before taking homogeneous degrees. Local cohomology starts in degree five. Restriction is therefore injective here. Finally take the required polynomial degree and linear equivariant projection.

## Two horizontal inputs

Use the [two-cocycle proof in five variables](quadratic-presentation.md#highest-two-cochains) on four variables. The terms with at most one external output covector use at most four independent covectors and the proof is unchanged. The terms with two identical external covectors also use at most four. The only other highest tensor has its two output labels alternating in the last two directions. Its scalar coefficient $C(p,q)$ on the first two momentum projections is symmetric under exchange and each degree is at least two.

Use the [cofactor argument](third-bracket.md#three-negative-entries) with three momentum slots instead of four. Split each momentum into two components $(x_i,y_i)$ of size two and the polarization as $(v_i,w_i)$, with $x_i(v_i)+y_i(w_i)=0$. For Taylor orders $d_i\ge2$ define $f_{ij}$ by taking the multidegree $(d_i,d_j-1,d_l)$ in $C(x_i+x_j,x_l)$, where $l$ is the remaining label. Let $D_i$ be the signed two-column cofactor $(-1)^i\det(w_j,w_l)$ with $j<l$ the remaining two labels. The cocycle equation on exponential fields is
$$
   \sum_{\substack{1\le i\le3\\\text{deleted slots}}}D_i
    \sum_{\substack{j\ne i\\\text{bracket partners}}}
       f_{ij}\big(x_j(v_i)+y_j(w_i)\big)=0 .
$$
Vary $v_i$ in the kernel of $x_i$. On the dense set of nonzero cofactors this gives
$$
   \sum_{\substack{j\ne i\\\text{bracket partners}}} f_{ij}x_j=c_i x_i
$$
with a scalar $c_i$ depending only on the $x$ components. Thus the three covectors obtained by replacing $x$ by $y$ and taking the difference of the two sides have weighted evaluations on the $w_i$ summing to zero with weights $D_i$. Taking two of the $w_i$ equal and the third independent shows the two corresponding covectors agree. Varying the $y$ components then gives $f_{ij}=f_j=-c_j$ for all $i\ne j$ and
$$
                  f_1 x_1+f_2 x_2+f_3 x_3=0 .
$$
For fixed $j$, the $d_j-1$ copies of $x_j$ are jointly symmetric with the copies in either other slot. There is at least one such common copy, so the whole tensor is symmetric. With the other two $x$ components equal and independent of $x_j$ the equation forces $f_j=0$. Continue to the full diagonal and polarize. This gives zero for every $f_{ij}$. At $k>2$ one degree of $C$ is at least three, and splitting it detects it in some $f_{ij}$.

## Vertical inputs

The differential preserves the number of vertical inputs because these form an abelian ideal. For two vertical inputs the coefficient is an alternating polynomial $A(p,q)$ in the first two momentum projections by the highest-weight rule. Use one horizontal and two vertical momenta $x,y,z$ with the horizontal polarization $u$ killed by $x,z$ and satisfying $y(u)=1$. The only surviving term gives $A(x+y,z)=0$ in degrees at least $2,1,2$ respectively, before restoring the factor $y(u)$. This kills every first degree at least three by polarization. Alternation kills the other side.

On a horizontal input $(p,u)$ and a vertical momentum $q$, the two highest cases are $B(p,q)L(u)$ and $A(p,q)q(u)$ with $L$ the last coordinate covector. The scalar factors depend only on the first two projections. Use two horizontal momenta $x,y$ with polarizations $u,v$ and one vertical momentum $z$. The cocycle equation is the value on their horizontal bracket and $z$, minus $z(v)$ times the value on $(x,u)$ and $y+z$, plus $z(u)$ times the value on $(y,v)$ and $x+z$. Prescribe the following pairings with $x,y,z,L$, setting all others to zero. This is possible on a dense set with free first two projections.

* For $B$ take $y(u)=L(v)=1$. The equation kills $B(x+y,z)$ in degrees at least $2,1,2$. Then take $z(u)=L(v)=1$ to kill $B(y,x+z)$ in degrees at least $2,2,1$ in $x,y,z$. These tests remove every term at $k>2$.
* For $A$ take $y(u)=z(v)=1$. The equation gives $A(x+y,z)=A(x,y+z)$ in degrees at least $2,1,1$ in $x,y,z$. Write $A_{a,b}$ for the separately polarized coefficient with $a+b=k+1$, $a\ge2,b\ge1$. At degree one in $z$ this gives
$$
 \binom{k}{a} A_{k,1}(x^a,y^{k-a};z)
        =(k+1-a) A_{a,k+1-a}(x^a;y^{k-a},z),\qquad 2\le a<k .
$$
Taking $a=k-1$ proves the symmetry of $A_{k,1}$ including the last slot. Hence every coefficient is that of the single symmetric polynomial $A_{k,1}/(k+1)$ on the sum of momenta, restricted to the retained orders. Multiplying by $q(u)$ is exactly the mixed bracket. This last term is a coboundary.

## Application at two vectors

Take raw count seventeen and $r\ge3$ in [the local section calculation](sections-pair.md#the-local-calculation). Use $s$ two-forms, $r$ fourth traces and the open passive tensor with or without the hook of additional size $\ell$. Let $\delta$ be one when using its strip, zero otherwise. Then $s+\delta\le3$. For a two-cochain let $d$ be total Taylor order on the two-forms. Remove the volumes of the $r$ fourth traces. The $s+\delta$ strips on the potentials of the two-forms and on the hook have total length $d+\ell+s+\delta$. The covariant target contains the rectangle of width $9-r$ with $r+2$ additional boxes from the vector outputs. Thus
$$
                  d+\ell\le (8-r)(s+\delta)+r+2\le20 .
$$
Use this bound on the coefficient submodule, stable since nonlinear action only lowers the orders. Filter by $d$ as in the [one-vector proof](sections.md#a-bound-by-three-strips). The remaining weight on $Y$ and the nonlinear fields is $45-17-\ell-d\ge8$. The preceding result applies to every graded piece, before linear projection. The estimates apply as well with fewer field arguments. Thus the local relative groups through degree two vanish for these terms without any assumption about the line stabilizer sign.
