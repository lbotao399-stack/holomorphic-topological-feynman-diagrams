# The ordered M2 interval at second order in the cubic invariant

Take the rank-one [line parameters](triality.md), the [later-left order](../../../../line-defects/m2-fusion/jump.md) and the [symmetric word basis](comparison.md). The normalized bulk multiplier is $J(z)/e$, where $z=[p,q]$. Its term at $\sigma_3=0$ is $m(z)=2\sinh(\sqrt{\sigma_2}z/2)/\sqrt{\sigma_2}$. Write $T(p)=t(\exp(p_x x+p_y y))$.

At $\sigma_2^n\sigma_3^2z^{2n+7}$ write $B_n$ for the coefficient of $T(p+q)$ in the symmetric Yangian bracket. Two families of ordered endpoint graphs give corrections $R_{2,n},R_{3,n}$ indexed by the number of probes on the line. The [Stokes identity](endpoint-stokes.md) gives the coefficient of the bulk multiplier
$$
 \boxed{\displaystyle B_n+R_{2,n}-R_{3,n}.}                         \tag{1}
$$
The $n=2$ value is
$$
 \frac{29}{3448811520000}+\frac{225067}{15455225036160000}
 -\frac{448099}{92731350216960000}
 =\frac{19736083}{1536\cdot24^2\cdot1229799445875}.
$$
Thus the M2 calculation recovers $b_5=-19736083/1229799445875$ in the [supergravity notation](theta.md). The [replay](endpoint.log) evaluates (1) through $n=6$. At the last power the line gives
$$
 b_9=-1536\cdot24^6(B_6+R_{2,6}-R_{3,6})
     =-\frac{4243004405093089}{111986911562017716583734375}.
$$
The ninth value was obtained from the line before comparing with the independent soft integral.

## Endpoint prescription

Use the physical coupling $e\,t$ of [the colour calculation](../../../../line-defects/m2-fusion/coproduct.md#which-scalar-mode-couples-to-the-identity). Let $C$ be its coupling to the ghost, $A_t$ its coupling to the time component of the connection. For the two-ghost part use the point-split relation
$$
 dC+\lim_{\tau\downarrow0} C(\tau)\,
       \mathcal P\exp\left(-\int_0^\tau A_t\,dt\right) C(0)=0.      \tag{2}
$$
Here $dC$ uses the bulk differential with the minus sign on the bracket. The later endpoint is on the left. Use connected heat contractions in the interval term, together with the ordinary product of the two ghost letters. Take holomorphic time-independent tests in the two ghost slots. These rules specify the finite calculation, without a choice of map on composite modes. The [direct Stokes calculation](endpoint-stokes.md) verifies (2) on these tests through $\sigma_3^2$. The [ordered heat faces](interval_all.md) give it at every order, with no additional line counterterm. This equality of integrals does not construct a full supported interval algebra beyond the [first-order formal-disc theorem](../../../../line-defects/m2-fusion/formal.md).

For $L$ line probes, $h$ internal cycles, $N$ bulk cubic vertices and $E$ propagators including the probe edges, the count with two external ghosts is
$$
 N=2h+L,\qquad E=3h+2L-1,\qquad
 \frac{e^{N+L}\delta^{E-N}}{e^2}
 =(e^2\delta)^{h+L-1}=(-4\pi^2\sigma_3)^{h+L-1}.
$$
Each participating bulk vertex therefore uses $m$ in the order-two graphs. A component with one external ghost has all its holomorphic momenta collinear, and a component without a test has zero holomorphic momenta. The scalar vertices in either component vanish. A propagator joining two line points pulls back to zero. A separate dressing cannot give a further term here. At exact coincidence, with two ghost endpoints and no integrated time, the propagators have full degree on the relative bulk positions and kill the common radial vector $(t,2\bar z,2\bar w)$. Holomorphic differentiations preserve this argument.

The free product in (2) gives the commutator. At $h=0,L=2$ the three-propagator jump, with the two derivative cubics, gives the [ordered triangle](comparison.md#exact-first-nonlinear-term) after moving it to the right. In fact for $0<u<v<1$ the two areas are $(1-v)z,uz$ and the later-left sign and $e^2\delta$ give $-\sigma_3 z/2$ per assignment in the product. The two assignments make a symmetric word, with no length-one remainder in this basis.

At $h=1,L=2$ short cycles vanish as in [Wilson fusion](../../../../line-defects/m2-fusion/kernels.md#transverse-selection). The only graph is the square, in three labelled arrangements. At $h=0,L=3$ two probes at a single vertex give zero. Indeed each incident two-form is a linear combination of $d\bar z\wedge d\bar w$ and the wedge of a time difference with the same barred one-form. Thus the graph is a chain of three vertices, one probe per vertex, with the two ghost tests at its ends. There are six time assignments. The external ghosts and all the probes are distinguished. The ordered Wilson integral carries no factorial. Moving the square to the right gives $-R_2$, while the tree has the additional minus from the first term in the Wilson exponential. Thus $B$ equals the bulk coefficient minus $R_2$ plus $R_3$, giving (1).

## Heat integral and signs

Fold the probes to one common spatial root. The paths of the resulting theta graph have lengths $(1,3,2)$ or $(2,2,2)$ for the square and $(2,2,1)$ for the tree. Use $a,b,c$ for their positive conductance fractions summing to one and $S$ for the sum of the conductances. The resistance tails are the fractions of the path time remaining after each insertion. Use the [theta current formula](theta.md#finite-moment-formula). A path with mean $m_i$ starts with current $w_i(m_1+m_2+m_3)-m_i$, where $(w_1,w_2,w_3)=(a,b,c)$, and increases by the corresponding momentum at each insertion.

For clarity the [component replay](endpoint.py) uses currents $I_e$ on directed edges. The incoming momentum at the tail is $-I_e$, at the head $+I_e$. Both trivalent junctions of the square are ordered by path. Interior flags are (incoming edge, ghost, outgoing edge). For each edge choose its missing direction $j$ in $t,\bar z,\bar w$ starting at zero. Split the complementary ordered directions between the tail and head into sorted lists of respective sizes $l,r$. The [edge sign](../../../../line-defects/m2-fusion/jump.md#the-three-propagators) is
$$
 (-1)^{j+r+l(1+r)}
$$
times the sign of sorting their concatenation. At a vertex move odd coefficients to the front and take the top form. The Wilson probes are in later-left order before all vertices, the two ghost probes odd and the middle component even. Reorder odd coefficients for edge contractions followed by the two external ghosts in $p,q$ order.

After Gaussian integration, an omitted holomorphic direction contributes $4I_e$ in that direction. There are four such factors. The omitted real directions use the edge time differences divided by twice the corresponding Schwinger times. For the square the centered covariance term vanishes by the radial argument at zero time difference. The replay checks this independently using the off-diagonal covariance $-S(w_i\delta_{ij}-w_iw_j)/2$ on paths $i,j$, where $\delta_{ij}$ is the equality indicator of path labels. After removing $S\tau/2$, the real means on the three paths are
$$
 (-ac,-bc,c(a+b))
$$
for the square. For the tree the path ending at time $\tau t_i$ has real mean $w_i(\sum_{\mathrm{paths}\ j}w_jt_j-t_i)$ after the same removal.

For path lengths $n_i$ the folded Kirchhoff determinant is $S^{-2}/(abc)$. The vertex volumes, heat denominators and four factors of $4$ give
$$
 \frac{4^{N-E+4}(4\pi^2)^2}{(4\pi)^5}=\frac1{4\pi}
$$
at order $\sigma_3^2$. The remaining measure before real means and the exponential is
$$
 S^{4-E}\,dS\,da\,db\prod_{\mathrm{paths}\ i} w_i^{3/2-n_i}
$$
times ordinary ordered resistance-tail measure. All formulas below use $[p,q]=1$. Homogeneity restores the powers of $z$.

### The square

The first two paths contain the external ghosts. For $(1,3,2)$ they are in order $p,q$ or $q,p$ on the second path, with tails $1>u>v>0$. For $(2,2,2)$ put $p,q$ on paths one and two respectively, with independent tails $u,v$ in $(0,1)$. The third path contains the folded probe root with momentum $-p-q$ at tail $r\in(0,1)$. The actual probe momenta are the incoming currents at the two split flags. Call them $x,y$ in time order. Write $A_i$ for the determinant of the first two incoming momenta at each of the four vertices.

The signed contraction after stripping the real means' common factor is $abc^2(u-v)$, its negative on the reversed assignment and its negative for $(2,2,2)$. The real integral is
$$
 \int_0^\infty S^{-2}(S\tau/2)^2
 e^{-S\tau^2c(a+b)/4}\,dS=\frac1{c(a+b)} .
$$
The symmetric length-one part of $T(y)T(x)$ is $m([y,x])T(p+q)/2$ at this order. Thus integrate
$$
 \frac{\pm(u-v)}{4\pi(a+b)}
 \left(\prod_{\mathrm{paths}\ i} w_i^{5/2-n_i}\right)
 \left(\prod_{\mathrm{four\ vertices}\ i}m(A_i)\right)\frac{m([y,x])}{2}       \tag{3}
$$
over the simplex and tails and sum the three assignments. The coefficient of $\sigma_2^n$ is $R_{2,n}$. For a monomial $a^i b^j c^k$ set $(X,Y,Z)=(7/2-n_1+i,7/2-n_2+j,7/2-n_3+k)$. Its simplex factor is $\mathrm B(X,Y)\mathrm B(X+Y-1,Z)/(4\pi)$, where $\mathrm B$ is the beta function.

### The tree

Put $p,q$ on the two long paths with independent tails $u,v$. The three probe momenta in path order are
$$
 (1-u)p+a(up+vq),\quad (1-v)q+b(up+vq),\quad c(up+vq).
$$
Write $x,y,z'$ for their order at times $0,\tau r,\tau$, $0<r<1$. The three vertex determinants are $cuv,-av,bu$. The signed contraction after removing the common real factor is $-abcuv$ for each time assignment. With $w_i$ the fraction of the path arriving at the middle time, put $\phi_i=\arctan(\sqrt{abc}/w_i)$. For the three dimensionless times $t_i$ in path order,
$$
 \int_0^1\!dr\int_0^\infty\!\frac{dS}{S}
 \frac{S\tau}2\,\tau
 e^{-S\tau^2\sum_{\mathrm{path\ pairs}\ j<k} w_jw_k(t_j-t_k)^2/4}
 =\frac{2(\pi/2-\phi_i)}{\sqrt{abc}}.
$$
Indeed for middle path three the quadratic is $c(a+b)(r-b/(a+b))^2+ab/(a+b)$. Completing the square gives the sum of the other two angles. The three angles sum to $\pi/2$ by the tangent addition formula.

The length-one coefficient of $XYZ$ in the symmetric basis of an enveloping algebra is $([X,[Y,Z]]+[Z,[Y,X]])/6$. Only the Moyal bracket enters here. For a time assignment integrate
$$
 -\frac{cuv}{2\pi}(\pi/2-\phi_i)\,m(cuv)m(-av)m(bu)
 \frac{m([y,z'])m([x,y+z'])+m([y,x])m([z',y+x])}{6}              \tag{4}
$$
over $a,b,u,v$. Sum the six assignments to obtain $R_{3,n}$ at power $\sigma_2^n$. All angular moments are elementary. For $\phi_3$ use
$$
 \partial_a\phi_3=\frac{\sqrt b}{2\sqrt{ac}(1-a)},\qquad
 \int_{1-b}^a x^i(1-b-x)^k dx
 =-\sum_{\substack{0\le h\le i\\\mathrm{binomial\ powers}}}
 \binom ih(1-b)^{i-h}(-1)^h\frac{c^{k+h+1}}{k+h+1}.
$$
Integration by parts against $b^j\phi_3$ has zero boundary term. Expansion of $(1-b)^{i-h}$ leaves beta integrals. In (3) and (4) the integrals of absolute values after these spatial moments are finite at each polynomial degree. Scaling $S$ by $\tau^{-2}$ makes the expressions independent of $\tau$. Finite upper heat windows disappear by dominated convergence as $\tau$ decreases after removing the lower cutoff at separated times.

For the symmetric **length-three** term the six angles combine without nested brackets. For general $z=[p,q]$ the coefficient at $\sigma_3^2$ is the integral of
$$
 c u v z^2\,m(cuv z)m(av z)m(bu z)
 \operatorname{Sym}_3(T(x),T(y),T(z'))
$$
over $a,b,u,v$. Reversal cancels the length-two commutator terms in the tree, and exchange of the endpoints cancels the symmetric quadratic part of the square. The replay integrates the cubic expression by factorial moments and compares 336 symmetric word coefficients with the Yangian recursion, independently of the length-one comparison.

## Arbitrary determinant power and choice of basis

Each term of (3) and (4) contains five Moyal multipliers. To compute order $n$ for the first $l$ factors with arguments $A_i$, scale their coefficient by $4^n(2n+l)!$ and call it $P_{l,n}$. Start with $P_{0,0}=1$, $P_{0,n}=0$ for $n>0$. Then
$$
 P_{l,n}=\sum_{\substack{0\le i\le n\\\mathrm{series\ orders}}}
 \binom{2n+l}{2i+1}A_l^{2i+1}P_{l-1,n-i}.
$$
Together with [the symmetric recursion](yangian.py) this is a finite line calculation at any $n$. For $n=0,1$ it gives
$$
 R_{2,0}-R_{3,0}=\frac1{5765760},\qquad
 R_{2,1}-R_{3,1}=\frac{4027}{2011327718400}.
$$
If represented solely on brackets by the [quadratic projection family](comparison.md#equivariant-projections), put $D_n=4^n(2n+8)!(R_{2,n}-R_{3,n})$ and $D_{-2}=D_{-1}=0$. Inverting its triangular moment formula gives
$$
 u_n=\frac{D_n-2D_{n-1}+D_{n-2}}{4^n(2n+4)!},
 \qquad u_0=\frac1{3432},\qquad u_1=\frac{2089}{399072960}.
$$
The effective shifts reproduce these brackets only. No extension to an arbitrary composite mode or compatibility of a projection with the coproduct is implied. Changing the word basis affects the three projections in (1) together. The full ordered expression (2) precedes the projection. The signed parameter $e^2\delta=-4\pi^2\sigma_3$ is fixed by the matrix-family line dictionary, while the present test sees its square.

Run `python3 -IB endpoint.py | cmp - endpoint.log` with SymPy and python-flint.
