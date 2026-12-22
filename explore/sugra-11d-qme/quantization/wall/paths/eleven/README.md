# Gauge degree twenty-two without a cycle at determinant order eleven

Use the complex $G$ with the first copy of the cycle generators in the [two-copy resolution](../higher/cycles.md). Its point gauge cohomology is the no-cycle cohomology, with a free action of translations. At gauge degree twenty-two and five vector arguments the integrated transport cohomology of this module vanishes at determinant order eleven. The term with an additional cycle in the second copy is separate.

## Two refinements of the spatial rows

Write $\mu$ for a point type in this module. The [four-dimensional skew calculation](../skew4/) bounds the spatial rows after removing the determinant cube. The following refinements are needed.

1. If $\mu_2\ge10$, then $\mu_3\le7$ and $\mu_2+\mu_3+\mu_5$ is odd.
2. The pair $\mu_2=\mu_3=9$ is absent.

For the first statement the number of omissions must be three, since all smaller counts give second row at most nine. Thus the head excess is seventeen, there are five doubletons, all even-even, and no other marks. Before the determinant cube put $\alpha_i=\mu_i-3$. In the [skew-matrix calculation](../skew4/#cohomology-of-the-skew-matrix) the case of Grassmannian degree zero would give $\alpha_2\le5$. Hence only Grassmannian degree two, residual degree one on the skew matrix and projective degree zero remain. Consequently $\alpha_3\le4$ and $\alpha_5\ge-1$. The latter follows because there is only one dual variable in the fibre cohomology, and the symmetric strip can only increase rows.

Use also the [rectangular calculation](../higher/kostant.md). Let $\lambda$ be its partition of at most eight rows and $I$ the five row indices in the spatial shuffle, numbering from one. Substitution in the odd-row sum gives
$$
 5=\sum_{\substack{i\in I\\i\ \mathrm{even}}}\lambda_i
     -\sum_{\substack{i\notin I\\i\ \mathrm{odd}}}\lambda_i.
$$
Here the sum of the spatial shifts is the rectangular degree, equal to three minus the complementary degree. Since $\lambda_2=\alpha_2\ge7$, among the shuffles of length at most three only
$$
               I=(1,2,4,5,6),\qquad(1,2,3,4,8)
$$
are possible. Indeed the other five choices of $I$ are $(1,2,3,4,5),(1,2,3,4,6),(1,2,3,4,7),(1,2,3,5,6),(1,2,3,5,7)$, each making the right side at least $\lambda_2$. The two retained shuffles have complementary degree zero. In the first case the three-row colour weight is $(\lambda_3+3,\lambda_7,\lambda_8)$. These entries have the same parity since a representation of the three-dimensional traceless space can contain an $\mathrm{SL}_2$ invariant only for equal row parities. This is the orthogonal invariant theorem in dimension three, allowing also the determinant. Now
$$
                 \alpha_2+\alpha_3+\alpha_5
                     =5+\lambda_3+\lambda_7-2
$$
is even. In the second case
$$
 5=\lambda_2+\lambda_4+\lambda_8-\lambda_5-\lambda_7
      \ge 7+2-4=5,
$$
since $\lambda_8=\alpha_5+3\ge2$ and $\lambda_7\le\lambda_3=\alpha_3\le4$. Equality gives $(\alpha_2,\alpha_3,\alpha_5)=(7,4,-1)$. Restoring the three determinants proves statement 1.

## The two nines

Use the [mark filtration](../endpoint.md#filtration-by-the-other-paths). In order to reach $\mu_2=\mu_3=9$ the term with three omissions has already been excluded by the second-row bound eight or third-row bound seven. At most two omissions remain. The doubletons and other path marks must supply six units of width after restoring the determinant cube. This requires five nonsingletons, all doubletons, and a positive power of the odd-odd singleton $\Theta$. The power $\Theta^b$ is one exterior word of length $b$. Every word must contribute to both rows two and three, so $b\ge2$. With $m$ omissions and $d$ even-even doubles the only possibilities are
$$
 (m,d,b)=(1,5,2),\quad(0,5,3),\quad(0,4,2).
$$
In the last case there is a mixed doubleton. Before all the marks and the determinant cube the second row must equal $d$.

### One omission

For $(1,5,2)$ the marks have trivial traceless colour. Use the [lift and Pfaffian test](../higher/low.md#lifting-to-three-auxiliary-variables) of a diagonal one-cocycle. At its highest auxiliary degree $k$ write $B$ for the Pfaffian contraction, $Y=P^i U_i$ and $p=2P^i s_i$, with $P$ the signed four-row Pfaffians of $D$. At $Y$-degree $j$ its spatial type before marks and the determinant cube belongs to
$$
    (\det E)^{j-1}\otimes
    \operatorname{Sym}^{7+k-2j}(\Lambda^2 E)
                   \otimes\operatorname{Sym}^{r} E
$$
for the remaining scalar degree $r$. Its second row is at most $6+k-j$. Thus $j\le k+1$. For $k\ge2$ the [second-divisor argument](../higher/low.md#the-two-possible-poles) applies since $j<2k$. Any obstruction on $p=0$ requires $j\ge k+1$ and
$$
          2k\le7+k-2j\le5-k
$$
by the [binary calculation](../higher/low.md#a-binary-calculation-at-rank-two), which is impossible.

At $k=1$ write $M=pI+\operatorname{ad}Y$. The invariant tensor $B$ is linear in $z$, the traceless auxiliary argument. Its coefficient matrix is a linear combination of
$$
  I,\qquad \operatorname{ad}Y,\qquad
  \langle Y,Y\rangle I,\qquad Y\otimes\langle Y,-\rangle
$$
with coefficients in $D,s$, by three-dimensional invariant theory. The equation $(M\partial_z)\wedge B=0$ says that the coefficient matrix of $B$ times $M^{\mathsf T}$ is symmetric. Comparing skew parts gives
$$
                  B=f Mz + g\,Y\langle Y,z\rangle .
$$
The first term comes from the polynomial primitive $f\langle z,z\rangle/2$. In the second term $g$ has $D$-degree four. The same binary calculation on $p=0$, now with $Y$ and $z$ along one nonisotropic traceless direction, gives divisibility of $g(xD_1+yD_2,s)$ by $xy$ on the indicated pencils. Hence $g$ vanishes at every rank-two $D$ and generic $s$. Indeed take $D_1=D$ and choose a rank-two form $D_2$ on a complementary three-space whose null line is killed by $s$, with $s$ nonzero on both two-plane blocks. Such choices exist for a generic $s$ and suffice by density. But $g$ needs a second row of length four after removing the determinant from the displayed spatial type. This forces its degree-four doubletons into the paired-row type $(4,4)$ before the symmetric strip. Restriction of this type to decomposable forms is injective by the Plücker description, or by irreducibility and the nonzero fourth power of an entry. Thus $g=0$.

Descend in $k$ by [subtracting the indicated full boundaries](../higher/low.md#descent). At $k=0$, invariance and $j\le1$ give $B=fY$. In the component linear in $U$ the uncontracted cochain has coefficients $R_i{}^j U_j$ for a matrix $R$ over $D,s$. Closure and the Pfaffian equation give
$$
              R D=-D R^{\mathsf T},\qquad P^{\mathsf T} R=fP^{\mathsf T}.
$$
For rank four, $R$ preserves the image of $D$ and has trace zero on that symplectic four-plane. The remaining line gives $\operatorname{tr}R=f$. At rank two every line in the three-dimensional kernel occurs as a limiting Pfaffian line, by adding a small rank-two block on that kernel. Thus $R$ acts by $f$ on the entire three-dimensional quotient by the image of $D$. Its trace on the image is still zero, so $\operatorname{tr}R=3f$. Hence $f$ vanishes on rank two. Again the required second row forces type $(5,5)$ on its doubletons, so $f=0$. This eliminates the one-omission term by the injectivity of the Pfaffian test.

### No omissions

For either remaining distribution the [degree-zero argument](../twenty.md#the-three-remaining-distributions) makes the diagonal cocycle polynomial in $D,s,Y$ with its marked coefficients. At degree $j$ in $Y$ the width before the final scalar strip is at most $d-j$. The second row equal to $d$ thus forces $j=0$ and paired-row type $(d,d)$ on the doubletons. Any mixed doubleton must now be scalar by colour invariance.

Take first $\Theta^3$, then $\Theta^2$ with a scalar mixed doubleton. In each case use the [off-diagonal joining](../frame.md#the-coupled-equation) with one $\Theta$ replaced by a traceless mixed doubleton. In the coefficient equation set $U=0$, take $D$ of rank two, and test the single hole on a vector $v$ annihilating both $D$ and $s$. This kills both the diagonal differential on the next unknown and the exterior relations. The remaining map differentiates the exterior word in $\Theta$ with coefficient
$$
                            v^i T_{ij}
$$
for an arbitrary traceless mixed two-form component $T$. In the second case retain one scalar and one traceless mixed component, so the existing scalar doubleton is a separate argument. No other source enters these equations after the preceding terms are removed. In fact the joining decreases the number of marked odd ends by one, and the other joining with an even-head singleton makes a tripleton, absent in the test.

The common annihilator of $D$ and $s$ has dimension at least two. For each nonzero $v$ in it, the contractions with $T$ span all covectors annihilating $v$. Together they span all covectors. Hence every derivative of the positive exterior word vanishes on rank-two $D$. Injectivity for $(d,d)$ again gives zero. This proves statement 2.

## Passing from point rows to transport coefficients

Choose homogeneous equivariant generators of the free translation module. If a generator has type $\rho=(a,b,c,d',e')$, every horizontal extension of it occurs in the point space by freeness and Pieri. In particular $(a,a,b,c,d')$ occurs. If $a\ge10$, statement 1 gives $b\le7$. If $a\ge11$ both $(a,10,b,c,d')$ and $(a,11,b,c,d')$ occur, contradicting the parity condition. If $a=9$ then $b\le8$ by statement 2. We have proved
$$
           a\le8,\qquad (a=9,\ b\le8),\qquad
                        (a=10,\ b\le7)
$$
as the three possibilities.

The Koszul multiplication of cycles in $G$ commutes with transport since that action is a derivation on products of invariant traces. Eliminate translations on the free module by moving them onto the vector arguments. Filter the result by increasing derivative degree of the generators. The undifferentiated transport moves by parts and cancels that on the vector slots by the divergence constraint. The terms with one derivative of the transporting field act by the linear representation. Higher Taylor terms lower the derivative degree on the gauge coefficient and hence also lower the generator degree, even if a remaining translation is moved to a vector slot. The associated complex at a generator of type $\rho$ is therefore point Chevalley–Eilenberg cohomology for positive divergence-free fields with coefficient $S_\rho E$. This use of a filtered action allows generator spaces invariant under the linear group alone.

## One covector for two quadratic fields

Let $C$ be a closed five-cochain with this tensor coefficient, at determinant order eleven. Work in the invariant component. Use contractions and Lie actions as in the [six-vector proof](../vectors/#the-six-vector-term-as-a-point-cochain). For a fixed nonzero covector $p$ take two commuting fields
$$
             X=p(z)^2 u,\qquad Y=p(z)^2 v,\qquad p(u)=p(v)=0 .
$$
Their double contraction vanishes. The other three vectors give three horizontal strips, and the four copies of $p$ give just one further horizontal strip. The gauge width $a<11$ cannot supply the remaining column height. Hence for $F(X)=\iota_X C$ we have
$$
                         \mathcal L_X F(Y)=\mathcal L_Y F(X).          \tag{3}
$$
For two arbitrary linear insertions, removing the three remaining horizontal strips requires two rows of length at least eleven on the gauge coefficient tensored with the two linear arguments. Even the two additional boxes are insufficient because $a+b\le17$. Thus the double contraction vanishes. Invariance gives zero contraction by brackets of linear fields as in the [degree-nineteen argument](../vectors/), hence by all of $\mathfrak{sl}_5$.

Polarize the remaining four fields by $u_j(e^{p_j(z)}-1)$ with $p_j(u_j)=0$. Take $p_1,\ldots,p_4,p$ independent and use them as coordinate covectors in this order. Write $e_i$ for the corresponding vector basis. Put $X_i=p(z)^2e_i$ for $1\le i\le4$ and denote the value of $F(X_i)$ on these four inputs at the coordinate frame by $T_i$. Use basis polarizations $u_j=e_\beta$ with $\beta\ne j$. When there are $k$ vertical polarizations $e_5$, the gauge weight in direction five is $9+k$. Indeed the required weight is eleven, the quadratic argument contributes two, and each vertical polarization subtracts one. In particular the only possible $k$ are zero and one. For $a\le8$ there are no such entries.

Write $R_i$ for the infinitesimal operation on the coefficient tensor that replaces direction five by $i$, with the common minus sign from the contragredient change of frame. Replacing the $i$th momentum by $p_i+t p$ acts on the coefficient by $\exp(tR_i)$. It also sends any vertical polarization to $e_5+t e_i$ and leaves the fixed quadratic unchanged. This follows by the elementary shear of the coordinate frame, of determinant one. As in the [differentiation test](../vectors/#differentiating-the-test), extend by zero on a forbidden polarization. On a frame entry $T$ the Lie action of $X_i$ is given up to an overall sign by
$$
               \partial_{p_{i5}}^2 T
              -2\sum_{\substack{r\\u_r=e_5}}
                     \partial_{p_{r5}} T\big|_{u_r=e_i}.
$$
Here $p_{r5}$ is the fifth component of momentum $p_r$. The constant subtraction in the exponential can produce only a linear field, already removed.

The lowering operators $R_i$ are free through degree $a-b$ from the top space of fifth weight $a$. More precisely their degree-$l$ action identifies that lower space with
$$
       \operatorname{Sym}^l\mathbb C^4\otimes
                    S_{(b,c,d',e')}\mathbb C^4,\qquad 0\le l\le a-b.
$$
They commute and span this space by the ordered enveloping algebra applied to a highest vector with the fifth direction first. Branching gives precisely the shapes formed by a horizontal $l$-strip on the four lower rows subject to the upper bound $a$ on the new first row. This bound is automatic for $l\le a-b$, so Pieri proves the asserted freeness.

If $a=10$ or $a=9,b\le7$, first take horizontal polarizations in (3). We obtain $R_i^2 T_j=R_j^2 T_i$. This is equality of polynomials of degree $a-9+2\le a-b$ in four free variables, with the $T_i$ of degree at most one. For distinct $i,j$, coprimality of their squares forces both coefficients to vanish. At $a=10$ repeat with one vertical slot. Every term changing a polarization now uses a horizontal entry, already zero. The same argument applies to the degree-zero coefficients.

Finally suppose $a=9,b=8$. There are no vertical entries. Test (3) with slot $i$ vertical and the others horizontal, using $X_i,X_j$ for $i\ne j$. The $X_i$ action vanishes since the changed polarization would be forbidden at slot $i$. The other side is
$$
                     2(R_j-R_i)T_i\big|_{u_i=e_j}=0.
$$
Degree-one freeness forces zero for every allowed choice of $u_i$. This eliminates the last possibility.

Independent momenta are dense, so all the contractions vanish. The fields tested span the divergence-free quadratics by polarization, since the only linear conditions on $p^2u$ for $p(u)=0$ are the traces. Generation and Cartan's identity give zero on all positive jets. This proves vanishing for the generator filtration and hence for the no-cycle term.
