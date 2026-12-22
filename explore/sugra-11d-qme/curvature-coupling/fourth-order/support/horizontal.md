# The tenfold cochain map in the relative complex

Use the notation of the [simple residue test](README.md), including the auxiliary differential $L$ on $Z$ and the support row $T$. The argument here works directly with basic cochains. It bypasses the relative-to-absolute edge map. At orders $k\ge3$ the [relative comparison](../STRONG.md) applies at ordinary degrees $m+4,m+5,m+6$, since $m=4+2k$. Outside the vanishing range of the punctured complex this calculation describes the **image** of support, with the ambiguity stated below.

## An equivariant homotopy

Use horizontal variables $\eta=\theta-\omega\cdot\xi$, with $\omega$ the linear ghost in the convention $\iota_A\omega=A$. The action here is dual to that on $f$. In these variables the horizontal space consists of polynomials independent of $\omega$. The basic space takes its $SL_5$ invariants. To compute $L$ there, set $\omega=0$ after applying the differential. In addition to the usual relative jet formulas this gives
$$
 \sum_i\eta_i(\partial_{\xi_i}+f_i)
 +\langle\xi,Qf\rangle\,\cdot
 -\sum_i(\Omega\cdot\xi)_i\partial_{\eta_i},\qquad
 \Omega=(Q\omega)|_{\omega=0}.
$$
Indeed $Q$ on the jets has no auxiliary letters, and $d_\xi\theta=0$. Differentiating $-\omega\cdot\xi$ leaves $-\Omega\cdot\xi$ at $\omega=0$. The curvature has only the two types $\tau X_2$ and $f F_1$. The last displayed term preserves $\#\tau+\deg_f-\deg_\xi$ and lowers exterior length. The top-$\eta$ projection is still $t$, since passing from $\theta$ to $\eta$ has triangular form. Here $Qf$ in the formula denotes the relative expression $-\tau^a F_{1,a}$.

For a splitting of the first term write
$$
 D_0=\sum_i\eta_i f_i,\qquad N_0=\sum_i\eta_i\partial_{\xi_i},
 \qquad
 h_0=\frac{\sum_i\partial_{\eta_i}\partial_{f_i}}
 {\deg_f+10-\#\eta}.
$$
Use zero when the denominator is zero. Exterior derivatives are left derivatives. The anticommutator of the numerator with $D_0$ is $\deg_f+10-\#\eta$ by the product rule. It commutes with both operators. Identify $T$ with top exterior terms without $f$ by the normalized section $i$ of [the main proof](README.md#why-higher-poles-drop-out). Let $t_0$ project to those terms under this identification. Then
$$
 D_0h_0+h_0D_0=1-it_0,\qquad
 h=h_0(1+N_0 h_0)^{-1}=(1+h_0 N_0)^{-1}h_0 .
$$
The inverses are finite on each monomial, by decreasing $\xi$ degree. All operators are equivariant. For $L_+=D_0+N_0$ we have $t L_+=0$ and $t h_0=0$, whence
$$
 t(1+N_0h_0)=t(1-D_0h_0)=t(it_0+h_0D_0)=t_0 .
$$
Multiply $L_+h+hL_+$ on the left by $1+h_0 N_0$ and on the right by $1+N_0h_0$. The result is
$$
 D_0h_0+h_0D_0+N_0h_0+h_0N_0
 +h_0(N_0D_0+D_0N_0+2N_0^2)h_0
 =1-it_0+N_0h_0+h_0N_0 .
$$
This is the same product with $1-it$ in the middle since $N_0 i=N_0^2=0$. Thus $L_+h+hL_+=1-it$. Also $h^2=0$, $hi=0$, $th=0$. In particular the finite formula $J_T=\sum_{j=0}^{10}(-h(L-L_+))^j i$ applies on basic cochains. The horizontal curvature can remove additional exterior labels, so the same termination and chain map proof hold.

## Computing the projection and its differential

Each nonzero term in $h$ lowers $\#\tau+\deg_f-\deg_\xi$ by one. The extra curvature term in $L-L_+$ has rise zero. Therefore the [five-translation count](README.md#why-higher-poles-drop-out) is unchanged. Starting with the simple coefficient $C$ the only relevant paths are the ten $f_i D_i$ actions. On those paths $h=h_0$, since no $\xi$ is present. At step $j$ of a path, starting at $j=1$, the denominator of $h_0$ is $1+10-(11-j)=j$. Every permutation of removals contributes the same ordered product modulo positive total derivatives. The exterior reordering sign cancels the sign of reordering the $D_i$ by the [balanced anticommutator](../../third-order/uniqueness/brackets/#computing-before-conservation). The reverse removal order has sign $(-1)^{10}=1$ as in the ordered calculation. The $10!$ terms cancel the denominator $1\cdots10$. Thus already in the relative integrated quotient
$$
 \pi e J_T(P_T)=D_1\cdots D_{10}C .
$$

Let $B^n_W$ denote the invariant quotient of the relative $V^n_W$ by positive total derivatives and all ten constant-action images in (1) of [the main proof](README.md). The simple projection onto $B$ intertwines $Q$ with $-q_+$, by the three source calculations there. In more detail, realize a derivative or a constant-action image as the simple coefficient of a $Q$-boundary. Applying $Q$ again gives zero and proves that $q_+$ preserves their sum. Realizing an arbitrary invariant coefficient by its simple monomial then gives $q_+^2=0$ modulo the sum. These realizations may be averaged over the compact form. This argument does not require a positive bracket on the quotient by derivatives alone.

The ordered product factors through $B$ and lands in $S$, by the anticommutator and commutation with derivatives. Indeed an additional $D_i$ on either side can be paired with the identical factor, leaving only derivatives. The chain identity for $J_T$ applied to a simple monomial, followed by $\pi Q=-q\pi$, proves
$$
 q(D_1\cdots D_{10}C)=D_1\cdots D_{10}q_+ C .
$$
Here $q$ is the integrated differential of $S$. The equality is initially in the integrated quotient allowing $f$. The inclusion of balanced positive symbols is injective at these lengths by the [positive transport comparison](../STRONG.md#the-two-filtrations). Explicitly, filter the total derivative resolution by positive length. The only surviving homology of the leading transport has all five translations. Thus at maximal positive length the leading quotient has no later relations. This step retains every integration by parts on $f$ in the definition of $q$.

Consequently the image in relative cohomology of a supported cocycle is detected by the simple test, allowing the simple projections of the kernel of $e\,t^{-1}$ as additional columns. This kernel is the connecting image from degree $m+4$ of $\operatorname{Cone}(e_{\rm basic})$, by the support sequence. Necessity follows because the lift of a zero image belongs to this kernel. Sufficiency follows by applying the tenfold chain map. A class without a supported lift must first be tested in the cone. In particular, when the absolute punctured complex is acyclic in the whole weight, the [connection argument](README.md#an-equivariant-complex-for-the-support-map) makes that basic cone acyclic. This holds at both $k=3,4$ by the planar weights six and ten. At these orders the simple projection on cohomology is split injective, with the tenfold map as left inverse after identifying support and ordinary cohomology.
