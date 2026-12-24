# Transverse fusion onto a quintet and a pair

At plane weight 74 the last homogeneous six-transverse term at four tails vanishes. Its [previous upper bound](../plane-thirteen-local/) was 68. For the Lie algebra $L$ of Hamiltonians on the formal plane modulo constants, with translations included and $E=-pq$, this gives
$$
                           \dim H^{13}(L,E)_{74}\le3452 .
$$
The new test uses the **unmarked** two-transverse bracket. Fuse two arguments of the quintet on the $5+2$ split at seven transverse arguments. The pair is a spectator. The minimum alternating tuple of four tails suffices.

## Which brackets survive

Take the last six-transverse cochain $Z$ of the [two-center calculation](../plane-thirteen-glue/), after the earlier projections have been removed. Its unmarked transverse differential at four tails must be exact in the seven-argument complex. Use generic weights on the quintet and the pair, each block of trace zero. Before imposing the traces, localize in the seven weights at every subset sum that is nonzero generically on this locus. In particular the individual weights are units. Then project to the split using the [active determinant](../plane-thirteen-three/#restricting-the-active-coefficient). On the split the active cohomology is concentrated in degree two, as each block has only its full collision at these weights. In degree fourteen this leaves one Witt argument, the translation. Exactness therefore forces zero on the translation cokernel.

Here is the separation of terms before that projection. Use vertical powers $q^{j+2}/(j+2)!$. For two slots of weights $s,t$ put $U=s+t$. The [binomial formula](../plane-thirteen-local/#localizing-the-two-transverse-bracket) has one part that uses the fused weight $U$, and other parts omitting one of $s,t$. The horizontal bracket also omits one target weight. Each distinct substitution of the six old weights gives a map of complexes, grouping permutations in the alternating space. Indeed in the cochain identity the preserving differential differentiates coefficients and never changes the substitution point. Interpolate arbitrary finite jets separately at the distinct points, before the trace constraints, as in the localization argument. This separates the identities. They extend to each source localization whose denominators are units at the corresponding target substitution. For fixed ordered pairs one can first use ordered coefficients, or average the identities with the appropriate exterior signs.

For every omitted weight the old total trace is a unit after localization, since modulo the target traces it is the negative of that weight. The active Koszul complex is then contractible by the constant direction. These parts give exact images. For fusion across the two blocks no old proper nonempty subset has zero trace generically. An old subset corresponds to a target subset containing both fused labels or neither. It cannot be precisely the pair or precisely the quintet. Thus the old localized system has only the full collision, and one may represent its class through active degree one. The fused-weight term preserves the active count at fixed tails. Indeed each undifferentiated new tail is an old tail times one linear factor. Differentiating on either fused position still leaves an old tail. Hence a cross-block fusion gives zero in active degree two.

For fusion of the two pair slots the fused-weight term contains $U^2$, zero on the pair trace. Use the original polynomial representative through active degree two here, before dividing by any fused weight. Evaluation of the split active class sets the traces to zero without differentiating the weights. This leaves only fusions inside the quintet.

## The projected bracket

Let $\xi_1,\ldots,\xi_5$ be quintet positions relative to their mean. Let $x$ be the pair mean relative to the same center. Fix $i<j$ within the quintet, write $s=u_i,\ t=u_j$, and put
$$
             y=\frac{s\xi_i+t\xi_j}{U},\qquad r=\xi_i-\xi_j,
             \qquad z=\frac{t\xi_i+s\xi_j}{U}
                    =y+\frac{t-s}{U}r .
$$
The old quartet positions are the three unchanged ones and $y$, with weights the three unchanged ones and $U$. On test functions of the two slots the fused part of the bracket is
$$
   \frac{U^2}{s^2t^2}\left(t\partial_{\xi_i}-s\partial_{\xi_j}\right)
      \bigg|_{r=0}
                 =\frac{U^3}{s^2t^2}\partial_r\bigg|_{r=0} .       \tag{1}
$$
The derivatives on the left are on the original positions, with the other slots held fixed. Equivalently use an arbitrary common origin during (1) and center the resulting polynomials afterwards. Thus it suffices to work modulo $r^2$.

Let $P$ be the monic position polynomial of the old quartet and $Q$ that of the pair. The new quintet polynomial is $P(v)(v-z)$ modulo $r^2$, since
$$
                   (v-\xi_i)(v-\xi_j)=(v-y)(v-z)\pmod{r^2}.
$$
This gives a factor $v-z$ for each tail. The projected active coefficient gives a further factor $Q(z)$. To verify it, let $A$ be the remainder map modulo $P,Q$ in the monomial bases. The active class on the two blocks is read at the two constant derivatives modulo their traces. In the original alternating cochain $\gamma$ this is
$$
         \gamma(1,H_P),\qquad H_P=(\det A)A^{-1}(0,1).
$$
Indeed $A^{-1}(1,0)+A^{-1}(0,1)=1$. The polynomial $H_P$ is zero modulo $P$ and equals the resultant, up to a common sign, modulo $Q$. Hence
$$
                 H_{P(v)(v-z)}(v)=Q(z)H_P(v)\pmod{P(v)Q(v)}
$$
by multiplicativity of the resultant. This identity at distinct roots extends polynomially by the complementary minors. A multiple of $PQ$ in an active argument gives an extra old tail and vanishes. Thus (1) uses only the old projected active class, including when the derivative hits the active basis. In the pair collision the internal degree is zero and $Q(z)=(x-z)^2$.

## Conversion to the moment ring

For a block at generic weights write $M_k$ for its $k$th moment. The first-active distribution evaluated at $1$, modulo the trace, is the generalized fraction with denominator sequence $M_1,\ldots,M_{n-1}$ and numerator the collision coefficient in the moment ring. This is the [Koszul and Čech comparison](../plane-witt.md#the-preserving-differential) on the $n-1$ difference variables. Explicitly, after reducing modulo the trace the remaining moments form a regular sequence supported at zero. In the Čech complex on these moments the inverse of the top Koszul comparison sends the numerator to its fraction, by dividing successively in each one-element Koszul complex. Replacing absolute powers by powers relative to a center is unit triangular. The pair denominator is unchanged under fusion.

Let
$$
                 R(v)=\prod_{k\ne i,j}(v-\xi_k)
$$
with the product over the three unfused quintet labels. In the old quartet $P(v)=(v-y)R(v)$. Write $M'_k$ for the quintet moments. In the new sequence replace the fourth moment by the moment of $P$, a monic triangular operation. At fixed origin the first three new moments equal $M_k$ modulo $r^2$, by the definition of $y$. The last becomes
$$
           sP(\xi_i)+tP(\xi_j)
             =r^2\,\frac{st}{U}
                   \frac{R(\xi_i)-R(\xi_j)}{\xi_i-\xi_j}.
$$
In the distribution representation $\partial_r|_{r=0}$ is the coefficient of $r$ in a test function, with denominator $r^2$. Therefore changing the denominator sequence $(M_1,M_2,M_3,r^2)$ to the four new moments multiplies the numerator by the displayed coefficient of $r^2$. This is the determinant change of generalized fractions, obtained by the top exterior power of the change of Koszul generators. The linear change of the two position variables to $y,r$ has determinant $-1$ independent of weights. Together with (1), the multiplier is, up to a common sign,
$$
                   \frac{U^2}{st}\,
                    \frac{R(\xi_i)-R(\xi_j)}{\xi_i-\xi_j}.         \tag{2}
$$
The divided difference is a polynomial of degree two. The ten choices of pair enter with the same sign in the invariant moment coordinates. Permuting the quintet gives the exterior sign on its alternating distribution and the same sign on the oriented position denominators. Formula (2) is symmetric in the selected labels.

## The minimum tail tuple

Use the [ordinary Laurent coefficients](../plane-thirteen-glue/#laurent-recurrence) $B_{\pi,d}$ on the old quartet and pair. Let $h=0,1,2,3$ denote internal degree in the quartet. In the new centered coordinates the old quartet mean is $-z/4$ and the old six-label mean is $(2x-z)/6$. Thus the old quartet centered positions are the three unchanged positions and $y$, all shifted by $z/4$. The old relative pair variable is $x+z/4$. For a tail variable $w$ measured from the old six-label mean the extra factor is
$$
                      v-z=w+\frac x3-\frac{7z}6 .
$$
The minimum exterior tuple $(0,1,2,3)$ is unchanged by a common translation of its monomials, by triangularity. After multiplying each by the extra factor, the old tuple at total degree $d$ is $\{0,1,2,3,4\}\setminus\{-d\}$, with coefficient $(x/3-7z/6)^{-d}$, for $-4\le d\le0$. These are the only nonrepeated choices. No extra translation correction occurs on this test. The single Witt argument is carried unchanged by fusion, and the cokernel of translation retains the simple center pole. Shifting that pole by a relative position preserves its residue.

At seven labels with two centers and four tails the exponent parameter is $1+h'$ for total internal degree $h'$. Take $h'=5$, giving precisely the minimum tails and the simple relative pole $x^{-1}$. The power of the old relative variable is $d-h$. Only $d<h$ can give a negative power. In addition to (2) and the substituted internal polynomial of degree $h$, the coefficient is
$$
 z^{3-h}\,[\eta^{3-h}]
           (1+\eta/4)^{d-h}(1-\eta)^2
                       (1/3-7\eta/6)^{-d}.                       \tag{3}
$$
Indeed the product before extracting $x^{-1}$ is
$(x+z/4)^{d-h}(x-z)^2(x/3-7z/6)^{-d}$. Its prefactor is $x^{2-h}$ at $\eta=z/x$. The expansion terminates in the internal moment quotient.

## Rank

Use the old coefficients before division by the weight products. For quartet degree $v$ retain the product of its four weights including $U$. The pair has degree $41-v$ and is unchanged. Its common factor can be dropped. Different $v$ are independent by the pair weight degree. Test (2) and (3) at twenty quintet weights of trace zero with no proper nonempty subset of zero trace. After centering and the linear moment there are three position variables. The three higher moments form a regular sequence of degrees two, three and four. In degree five use the three coordinates left by reduction, equivalently the coefficient of $t^5$ in
$$
                           (1+t)(1+t+t^2)(1+t+t^2+t^3).
$$
The [calculation](check.py) evaluates at $(1,a,b)$ for nonnegative integers $a+b\le5$ and removes all multiples of the moments. The rank per $v=11,13,\ldots,39$ over the field of 251 elements is
$$
           1,2,4,6,8,10,14,16,20,24,28,32,38,42,48 ,
$$
summing to 293. Keep **all** the equations with the same lifted coordinates as in the [joint localization rank](../plane-thirteen-local/#joint-rank). This avoids any inference about projections of kernels from modular ranks alone.

The [joint matrix](check.log) has $24841+900=25741$ rows, $29637+534=30171$ tested columns and rank 13432. The ambient dimension is $12898+534=13432$. The sampled weights and the independent moment minors lift over the rationals as before. All actual coordinates therefore vanish. This removes the last six-transverse term after the [earlier projections](../plane-thirteen-descent/), giving
$$
                         (23+792)+(14+96+203)+2324=3452 .
$$
The bound does not decide the coupled five-tail contribution or prove vanishing of the plane cohomology.

Run with Python, NumPy, python-flint and a C++20 compiler.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
