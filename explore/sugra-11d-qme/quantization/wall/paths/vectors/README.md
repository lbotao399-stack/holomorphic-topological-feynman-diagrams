# Five and six vector arguments at determinant order ten

Let $K$ be the [orthogonal trace kernel](../README.md). Compute gauge cohomology first, using [translation freeness](../README.md#why-integration-costs-no-additional-gauge-degrees). In the integrated transport complex with $50+h$ derivatives at vector count $h$, the entries at $(q,h)=(19,6),(20,5)$ vanish after transport cohomology. Here $q$ is gauge degree. All larger vector counts in total degree twenty-five are absent since $q\ge19$.

## Five vectors

Write one vector as the divergence of an arbitrary skew potential, and integrate by parts off that potential. Test another vector on a polynomial of degree at most two, as in the [polynomial insertion test](../README.md#the-three-terms-in-total-degree-twenty-one). The spatial type $\mu$ of the point gauge coefficient, tensored with a horizontal strip of length at most two and three arbitrary horizontal strips on the remaining vectors, must couple to
$$
           (\det E)^{10}\otimes\Lambda^2 E\otimes E^{\otimes4},
$$
where $E$ denotes the five first-jet directions. The exterior pair represents the potential. Remove the three arbitrary horizontal strips first. The second row must still have length at least ten, so $\mu_2\ge8$. This contradicts the [bound $\mu_2\le7$](../twenty.md). Consequently any closed cochain has zero contraction by all divergence-free polynomial fields of degree at most two. Cartan's identity and generation then give zero on every jet.

## The six-vector term as a point cochain

The [gauge-degree-nineteen module](../nineteen.md) is
$$
            \operatorname{Sym} E\otimes(\det E)^3
                           \otimes\operatorname{Sym}^2(\Lambda^2 E).
$$
Move every translation on this free module to the vector arguments. The generator in derivative degree nineteen uses only first gauge jets, so the vector action on it at the origin uses only the Jacobian. The term with the undifferentiated transporting vector moves by parts to the vector arguments, cancelling their undifferentiated transport because divergence is zero. Hence the resulting differential is point Chevalley–Eilenberg transport for divergence-free fields vanishing at the origin, with the indicated finite tensor of first jets as coefficients. In particular quadratic fields act trivially on this tensor. The six vectors use $50+6-19=37$ derivatives.

Let $C$ be an invariant closed six-cochain. Write $\iota_X$ for insertion of a vector field $X$ and $\mathcal L_X=d_X\iota_X+\iota_X d_X$ for its action. Here $d_X$ denotes the vector differential. Two insertions of Taylor orders at most two give zero. Indeed before adding the other four horizontal strips the width is at most $5+2+2=9$, whereas the target has fifth row at least ten. For two linear divergence-free fields the individual contractions are closed by invariance. Their double contraction is zero, so contraction by their bracket also vanishes. The linear algebra $\mathfrak{sl}_5$ is perfect, hence $C$ vanishes on one linear insertion.

For quadratic divergence-free $X$ put $F(X)=\iota_X C$. Cartan's identity and the double contraction give the necessary equations
$$
             \mathcal L_X F(Y)-\mathcal L_Y F(X)=0
                 \qquad\text{when }[X,Y]=0 .                    \tag{1}
$$
In this formula $F(Y)$ is a five-cochain with $Y$ held fixed. Similarly any invariant five-cochain $P$ vanishes on one linear or quadratic insertion by width $5+2<10$. Hence $\iota_X d_X P=\mathcal L_X P$. We prove that (1) forces $F(X)=\mathcal L_X P$ for a single such $P$. Then $C-d_XP$ has zero contractions by linear and quadratic fields. These generate all positive divergence-free polynomial vector fields by the [bracket argument](../README.md#the-three-terms-in-total-degree-twenty-one), proving exactness.

## Coordinates on five momenta

Polarize the five remaining fields by $u_i(e^{p_i(z)}-1)$ with $p_i(u_i)=0$, using covectors $p_i$ and vectors $u_i$. These separate the divergence-free jet coefficients by the incidence equation $p_i(u_i)=0$. Evaluate the symmetric square of the gauge exterior pair against two independent alternating forms $D,D'$, symmetrically. Remove the common gauge determinant cubed. Write $B$ for the matrix with rows $p_i$, and work first on $\det B\ne0$.

By covariance every symbol here is $(\det B)^7$ times its multilinear array at $B=I$, evaluated on
$$
       Bu_i,\qquad B^{-\mathsf T}DB^{-1},\qquad
       B^{-\mathsf T}D'B^{-1},\qquad B Y(B^{-1}z)
$$
with the last argument present only in $F(Y)$. Indeed the residual determinant exponent is $10-3=7$. Permuting the five momenta already changes the determinant factor by the alternating sign, so simultaneous permutations of row and coordinate labels preserve the array. In particular every such array for $P$ gives a polynomial positive-jet cochain. Each exterior pair uses a two-row minor of $B^{-1}$, with just one power of $\det B$ in the denominator by complementary minors. Thus five determinant factors remain. For $F$ the two further inverse entries still leave at least three. The momentum degrees are respectively $35+5-4=36$ and $35+5-4-1=35$, as required.

At the identity frame take $u_i$ to be any basis vector other than the $i$th, giving $4^5$ assignments. Use the 55 unordered pairs of basic exterior two-forms. For the quadratic argument, in coordinates $z_i$ and basis vectors $e_i$, use
$$
  Q_{\alpha;\beta\gamma}(z)=z_\beta z_\gamma e_\alpha
   -\tfrac12\delta_{\alpha\beta}z_\gamma^2 e_\gamma
   -\tfrac12\delta_{\alpha\gamma}z_\beta^2 e_\beta,\qquad
   \beta\le\gamma,\quad(\alpha,\beta,\gamma)\ne(\alpha,\alpha,\alpha).
$$
Here $\alpha,\beta,\gamma$ label coordinates, and $\delta$ is equality of labels. These are the 70 divergence-free quadratics since the subtracted terms cancel their divergence and the retained monomials are distinct. Equivalently extend the arrays by zero on the five pure diagonal monomials. The code takes twice each argument in the equations, clearing denominators.

The [orbit construction](check.cpp) assigns one variable per simultaneous permutation orbit, with signs for reversals in the exterior pairs. A negative stabilizer forces zero. There are 489 variables for $P$ and 33,192 for $F$. The 505 test entries for the other arguments retain even the negative-stabilizer orbits because the inserted quadratic arguments transform as well.

## Differentiating the test

For $X=z_\beta z_\gamma e_\alpha$ use the bracket on each of the five fields. Up to the common sign of the Lie action its value on a symbol $T$ at the frame is
$$
 \sum_{\substack{i=1,\dots,5\\\mathrm{vector\ slots}}}
 \left[
  (p_i)_\alpha\,\partial_{(p_i)_\beta}\partial_{(p_i)_\gamma} T
 -u_i^\beta\partial_{(p_i)_\gamma} T\big|_{u_i=e_\alpha}
 -u_i^\gamma\partial_{(p_i)_\beta} T\big|_{u_i=e_\alpha}
 \right]_{B=I}.
$$
The components $u_i^\beta,u_i^\gamma$ outside the derivatives retain the original vector. The bracket with the constant subtraction in the exponential produces a linear term, invisible to these symbols. To evaluate derivatives, extend the array by zero on the forbidden component of each $Bu_i$. This extension may be used because the full divergence-free bracket stays in the divergence kernel.

Let $R_{i\beta}$ be the infinitesimal matrix unit on the displayed arguments, including the determinant power. It contributes $7\delta_{i\beta}$, replaces each vector label $\beta$ by $i$, and replaces each covector label $i$ by $\beta$ with minus sign. Apply this also to all three indices of the fixed quadratic argument, including its diagonal correction. The first derivative uses $R_{i\beta}$. The second derivative along row $i$ uses
$$
                 R_{i\beta}R_{i\gamma}-\delta_{\beta i}R_{i\gamma}
$$
on the input tensor. This follows by comparing $(I+sE_{i\beta})(I+tE_{i\gamma})$ with the additive change of frame, where $E_{i\beta}$ is the elementary matrix.

## Exact rank

Choose all pairs of basis quadratics for which every output direction of either polynomial is absent from the coordinate factors of the other. These 825 pairs commute termwise. The [replay](replay.log) checks the composition with the incoming map exactly over the integers for all $505\cdot825=416625$ equations. It gives
$$
 \operatorname{rank}(P\mapsto F)=489,\qquad
 \operatorname{rank}\text{ of (1)}=33192-489=32703.
$$
For the second rank fix to zero the 489 coordinates that supplied independent rows of the incoming map. Stacking these coordinate equations with (1) gives full column rank modulo both $1009$ and $1013$. The first two sparse passes can discard expensive rows. The last substitutes the remaining free coordinates into the original equations. Each pivot supplies a rational lower bound. The exact composition and the incoming lower bound give the matching upper bound.

Run `bash replay.sh | cmp - replay.log` with a C++17 compiler.
