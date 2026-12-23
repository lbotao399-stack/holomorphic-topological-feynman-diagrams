# Absolute cochains with support on the nondegenerate open

Take the same invariant open set of first jets, the same local cohomology supported at the constant two-form $f=0$, and the same principal weight $5T$ as in [the relative calculation](hessian.md). Assume $T=2k-3>0$ is odd. The absolute supported cohomology in degree $T+12$ on this open **vanishes**. This includes $k\ge9$, when the relative supported calculation can give nonzero classes. The result imposes no vanishing on the excluded first jets or on strict relative primitives.

## An equivariant model on the open

Here are details for using the linear-field spectral sequence on this nonaffine open. Let $G=SL_5$, $\mathfrak h=\mathfrak{sl}_5$, and $A=F_1$. Choose a finite set of homogeneous equations cutting out its closed complement in the affine first-jet space. Include the span of their $G$-translates, still finite dimensional by homogeneity. Write the resulting covariant list as $P(A)$ and introduce even auxiliary coordinates $\xi$ in the dual representation, with
$$
 P(A)\xi=1 .
$$
Assign each dual coordinate the negative of the ordinary degree and the principal weight of its paired equation. The new affine variety is an affine-space bundle over the open. Adjoin the odd coordinates $D\xi$ of degree one higher, imposing
$$
 (DP)\xi+P D\xi=0,\qquad D^2\xi=0 ,
$$
where $D$ on the old letters is the absolute Chevalley–Eilenberg differential. All degrees here count ordinary cochain degree, with the given parities kept separately. The auxiliary variables act on the Laurent coefficient module by tensor product.

This model computes derived sections of the absolute complex. On each principal open where one component of $P$ is invertible, eliminate the paired $\xi$ and its differential. The remaining auxiliary variables form the polynomial de Rham complex of affine space. Its constants give a quasi-isomorphism by contraction with the fibre Euler field divided by total fibre degree on every positive fibre degree. This works on the intersections too. Conversely the lifted cover computes ordinary global sections on the new affine variety. Term by term this is affine Čech exactness for quasi-coherent modules, and the cover degree is bounded.

Extend insertion of $L\in\mathfrak h$ by $\iota_L\xi=0$ and $\iota_L D\xi=L\cdot\xi$. The two relations are stable under these operations, since $P\xi$ is invariant. The Cartan formula on each generator gives the rational diagonal linear action. For the linear-field connection $\omega$ of the [curvature comparison](../curvature-coupling/fourth-order/#relative-and-absolute-obstructions), let $\theta$ be $D\xi$ minus its linear-field component. Thus $\theta$ is horizontal, and the relation becomes
$$
 P\theta=-(D_{\rm hor}P)\xi .
$$
The horizontal projection of $D$ on $\xi$ is $\theta$, and on $\theta$ it is the curvature acting on $\xi$, up to sign.

The filtration by $b+j$ of the relative calculation gives the same relative pages in this model. Indeed $D_{\rm hor}P$ strictly lowers the filtration when acting on coefficients, since varying $A$ uses a translation or a constant form. The curvature also strictly lowers it. At fixed $b+j$ the new relations and differential consequently give the vertical affine-space de Rham complex with $P\theta=0$. One can split this relation by the projector $1-\xi P$ to see there is no further associated-graded relation. The preserving differential is the sum of that fibre differential, the positive bracket, and the transport of $f$. The latter two are linear over the first-jet ring. This again computes the previous derived sections by the same affine cover. The invariants can be taken after computing the preserving page since all global modules in the affine model are rational $G$-modules. Each $\xi$ has equal principal weight and degree, the number of $\theta$ is bounded, and the excess estimate of the relative calculation still gives a finite filtration in each bidegree. The only term which can increase $j$ on the first differential remains the constant-form Pfaffian acting on translations. Thus the relative calculation, including its collapse, applies to the horizontal invariant subcomplex here.

## The quadratic curvature acts surjectively

Recall that $10+b$ is the Laurent denominator degree and $5-j$ counts translations. In ordinary degree $d$ the associated graded of the surviving relative cohomology has
$$
 j=0,\qquad b=2m,\qquad 3v=d-T-5+2b,\qquad T+v\text{ even}.
$$
Here $v$ counts distinct positive powers $p$ with sum $T$ in the vertical fields $R^p\partial_z$. For each partition the remaining horizontal polynomial, in the squared norms $u,w$ of the two Hodge summands, is a multiple of
$$
 H_m=\sum_{\substack{0\le i\le m\\\mathrm{Hodge\ degrees}}}
       \binom{2m+2}{2i+1}u^i w^{m-i}.
$$
The curvature $\Omega=D\omega+\omega^2$ is horizontal, with terms from a translation and a quadratic vector jet, and from $(f\wedge A)^\sharp$. Each term lowers $b+j$ by one. Multiplication by $\operatorname{tr}(\Omega^2)$ is therefore a relative cochain map of degree four lowering the filtration by two.

At $j=0$ all translations occur, so the terms containing an extra translation vanish. At $A=dz\wedge dR$ the remaining endomorphism vanishes on $\partial_z$ and is the skew endomorphism of the horizontal Hodge dual of $f_{\rm hor}$, up to sign. In the orthonormal frame of the relative calculation its square has trace $-2\|f_{\rm hor}\|^2$. Laurent multiplication makes the induced map on the horizontal dual polynomial
$$
 -2(\Delta_++\Delta_-).
$$
The mixed components of $f$ wedge to zero with $A$, so this operation is independent of the lift to the full Laurent module. It commutes with the Pfaffian differential. Since $\Delta(u^i)=2i(2i+1)u^{i-1}$ in three variables, the two Laplacians separately send $H_{m+1}$ to $(2m+4)(2m+3)H_m$. Hence
$$
 [\operatorname{tr}(\Omega^2)]\colon H_{m+1}\longmapsto
       -4(2m+4)(2m+3)H_m .
$$

For every target there is a source with the same partition in degree $d-4$ and Laurent excess $b+2$. The source has the same reflection parity. This proves surjectivity on the associated graded and hence on the filtered relative cohomology, by successive subtraction starting at the largest filtration value. Its kernel consists exactly of the filtration-zero classes. Indeed every positive leading filtration value maps injectively on that graded piece, whereas filtration zero maps to zero. The kernel has $b=0$ and $d=T+5+3v$ with $v$ odd.

## Passage to absolute cochains

Filter by degree outside the linear-field ghosts, including the support shift in that degree. The filtration has bounded width because $\dim\mathfrak h=24$. The horizontal splitting above identifies the preserving differential with the $\mathfrak h$ differential on horizontal coefficients. For a rational $G$-module its cohomology is the invariant space tensored with scalar $\mathfrak h$ cohomology, by the finite-dimensional semisimple Lie algebra theorem and passage to the union of finite-dimensional submodules. The next differential is the relative differential. Thus the second page is the relative supported cohomology tensored with the exterior algebra of the four standard primitive classes of $\mathfrak{sl}_5$ in degrees $3,5,7,9$. Denote them by $\eta_3,\eta_5,\eta_7,\eta_9$.

For $i=2,3,4,5$, the cochain
$$
 i\int_0^1\operatorname{tr}
   \bigl(\omega(tD\omega+t^2\omega^2)^{i-1}\bigr)\,dt
$$
restricts to a nonzero multiple of $\eta_{2i-1}$ and its differential is $\operatorname{tr}(\Omega^i)$, by the Bianchi identity. These scalar cochains act on supported cochains as a module. Multiplying the transgressing cochains by closed relative representatives shows that pages two and three have zero differential and that the fourth differential is multiplication by $[\operatorname{tr}(\Omega^2)]$ on removing the degree-three generator, after normalizing that generator by this restriction. The other three primitive generators carry no differential on this page.

Surjectivity eliminates every term without $\eta_3$. The remaining terms are the kernel above times $\eta_3$ and an arbitrary subset of the higher primitive generators. With $\epsilon_i\in\{0,1\}$ for their exterior occupations, their total degrees are
$$
 T+8+3v+5\epsilon_5+7\epsilon_7+9\epsilon_9 .
$$
For positive odd $v$ none equals $T+12$. This proves absolute vanishing in the obstruction degree. Moreover every relative supported class has zero absolute image in all degrees on this open, since it is a quadratic curvature multiple and admits the indicated Chern–Simons primitive after passage to absolute cochains.

[Arithmetic replay](hessian-transgression.py) checks the trace matrix, the radial recursions, and the degree exclusion. The argument above holds for arbitrary positive odd $T$.
