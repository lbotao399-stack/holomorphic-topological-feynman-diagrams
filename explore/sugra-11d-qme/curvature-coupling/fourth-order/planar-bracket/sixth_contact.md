# A six-loop and an eight-loop constraint from the planar bracket

Take a traceless normal endomorphism $M$ with
$d=-\operatorname{tr} M^2/2=0$ and $V=(\operatorname{tr}M^3)^2\ne0$.
For instance the cyclic permutation matrix in the [two-loop test](README.md#the-two-loop-correction-to-jacobi) gives $V=9$.
The [triality dictionary](triality.md) gives
$\sigma_2=0$ and $\sigma_3^2=-1536s^3V$, with $s=\lambda g$.
On the calibrated branch
$$
 s^3 V=\frac{g^4\hbar^2 V}{14\,155\,776\pi^{10}} .
$$
Thus each power of $s^3 V$ counts one loop pair, including the order carried by corrected vertices. In the [scalar master equation](all-orders.md#the-scalar-equation), take the sum of all **positive-loop** terms. A six-loop coefficient of this sum is fixed by two lower interactions. An eight-loop coefficient is fixed by the four-loop interaction alone.

Use the incoming planar areas $x=[01]$, $y=[12]$, $z=[20]$. Write $b_3$ and $u_6$ for the two known terms in the [cubic multiplier](README.md#from-eleven-dimensions-to-five),
$$
 \begin{aligned}
 F(x)&=x+s^3V b_3 x^7+s^6V^2u_6 x^{13}\pmod{s^9},\\
 b_3&=-\frac{323}{675675},\\
 u_6&=\frac{1269564409782206959376506853}{798918882210190353743381250000}
 -\frac{797704860384712945817527}{4954395385692089745408000000}\pi^2>0 .
 \end{aligned}
$$
For each row take the coefficient indicated on the left in
$\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}(384Vs^3/\pi)^r\mathcal O_{2r}(F)$.

| Total order | Coefficient | Integrated value | Sign |
|---:|:---|:---|:---:|
| 4 loops | $s^6 V^2 x^7 y^5 z^2$ | $-21b_3^2$ | $-$ |
| 6 loops | $s^9 V^3 x^7 y^{11} z^2$ | $-78b_3u_6$ | $+$ |
| 6 loops | $s^9 V^3 x^{13} y^5 z^2$ | $-21b_3u_6$ | $+$ |
| 8 loops | $s^{12} V^4 x^{13} y^{11} z^2$ | $-78u_6^2$ | $-$ |

The two six-loop coefficients have ratio $26/7$. Their product equals that of the four- and eight-loop entries. Both six-loop entries are transcendental. At eight loops the coefficient of $\pi^4$ is strictly negative. The signs use [rational bounds on $\pi$](soft_distinct.md).

## Why these momentum coefficients are fixed

The tree contribution is
$$
 F(x)F(y-z)+F(y)F(z-x)+F(z)F(x-y).
$$
At $d=0$ every area power in a single multiplier is $1$ modulo $6$. For positive integers $i,j$, select $x^{6i+1}y^{6j-1}z^2$. The second and third products vanish in this coefficient because their single-area powers would have to equal $6j-1$ or $2$. Expanding the first product gives the exact identity
$$
 \begin{aligned}
 &[x^{6i+1}y^{6j-1}z^2]\!
 \sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
       (384Vs^3/\pi)^r\mathcal O_{2r}(F)\\
 &\qquad=-\binom{6j+1}{2}
       \big([x^{6i+1}]F(x)\big)\big([x^{6j+1}]F(x)\big).
 \end{aligned}                                                    \tag{1}
$$
Every two-by-two minor of this array vanishes. A new cubic at order $i+j$ enters through a tree containing a factor of the first power of an area. None of the three selected exponents is one. This is why even changing the new coefficient cannot remove the response. The signs count the compensating contact, with the opposite sign for the binary Jacobiator.

## Removing all two-loop graphs at order six in the loop parameter

The coefficient of $s^9V^3$ contains the bare six-loop integral and a four-loop integral with one insertion of the two-loop vertex. With $D$ the first variation of the contact in its cubic input, their sum obeys
$$
 \begin{aligned}
 &\left(\frac{384}{\pi}\right)^3\mathcal O_6(x)
  + b_3\left(\frac{384}{\pi}\right)^2D\mathcal O_4(x)[x^7]
  + ([V^3]c_9) J_{1,19}\\
 &\quad=-b_3u_6 J_{7,13}
   -u_6\Theta\left(\sum_{\mathrm{sites}\ i} A_i^{12}\right)
   -b_3^2\Theta\left(\sum_{\substack{i<j\\\mathrm{site\ pairs}}} A_i^6 A_j^6\right).
 \end{aligned}                                                     \tag{2}
$$
Here $J_{m,n}$ is the sum of the two cyclic tree products of powers $m,n$ as in [the four-loop projections](projections.md#eliminating-the-unknown-action-coefficients).
The six $A_i$ are the areas of the theta vertices. The functional $\Theta$ includes the six original area factors and $384/\pi$ with the two [theta signs and symmetry divisors](theta.md).
A vertex of power thirteen occupies one site. Two vertices of power seven occupy an unordered pair of **distinct** sites. There are six and fifteen choices, respectively.

For the $x^7y^{11}z^2$ coefficient the two theta integrals, before the factors in (2), give
$$
 -\frac{156907132296093401}{293677566869639452500},\qquad
  \frac{2654692210012165093}{25197535237415065024500}.
$$
Since the tree columns $J_{1,19},J_{7,13}$ give $0,78$, the integrated prediction is
$$
 \boxed{\begin{aligned}
 &[x^7y^{11}z^2]\left(
 \left(\frac{384}{\pi}\right)^3\mathcal O_6(x)
 + b_3\left(\frac{384}{\pi}\right)^2D\mathcal O_4(x)[x^7]\right)\\
 &=\frac{11107308759873991601}{293677566869639452500}\,u_6
 -\frac{857465583833929325039}{35614859836406582127029070937500}.
 \end{aligned}}                                                     \tag{3}
$$
Multiplying (3) by $10^{13}$ gives a number strictly between $772$ and $773$. The nonzero rational multiple of $u_6$ makes (3) transcendental. In particular the two-loop graphs with arbitrary adjustment of $[V^3]c_9$ cannot satisfy the equation by themselves.

For the finite frames $(p_0,p_1,p_2)=((1,0),(0,1),(i,j))$, take the first two terms of (2) at $(2,3)$ divided by $542784342240$, minus their value at $(1,2)$ divided by $1160164320$. The denominators are the two values of $J_{1,19}$. The resulting prediction is
$$
 \frac{1284725747981306189764157507}{397605675428489606886958950399600}u_6
 -\frac{422514742360611778477615991}{142174339600430882643913377278066151000000}>0 .
$$

## The undetermined direction

Each degree-twenty alternating polynomial has eight coordinates. In the [invariants of the four balanced waves](projections.md#the-remaining-two-coordinates) use the basis
$$
 \Delta(P^7,P^5Q,P^4H,P^3Q^2,P^2QH,PQ^3,PH^2,Q^2H).
$$
After the Vandermonde factor $\Delta$, these are all solutions of the degree equation $2a+4b+6c=14$ for $P^a Q^b H^c$. The [table](sixth_contact.log) gives both theta columns and both tree columns. The first eight frames are independent. The other two check the reconstruction. Equation (2) determines seven of the eight coordinates of the combined six- and four-loop term up to the single direction $J_{1,19}$.

On the [soft frame](all-orders.md#recursion) $(x,y,z)=(\tau,1,2\tau)$, the first coordinate is multiplied by $2\cdot3^7$ at cubic order in $\tau$ and all others vanish. Hence
$$
 \begin{aligned}
 &[\tau^3]\left(
 \left(\frac{384}{\pi}\right)^3\mathcal O_6(x)
  + b_3\left(\frac{384}{\pi}\right)^2D\mathcal O_4(x)[x^7]\right)
  +342[V^3]c_9\\
 &=-\frac{1009112668886261011}{34947630457487094847500}\,u_6
 -\frac{14969296388608114981}{498608037709692149778406993125000}.
 \end{aligned}
$$
One combined soft period remains for the cubic. The individual bare six-loop sum is not separated by (2). These constraints concern the integrated planar heat prescription. They supply a necessary test on any full lift satisfying the reduction hypotheses. No further relation on $g,\lambda,\hbar$ follows.

## Replay

Use Python with python-flint in this directory. The first command checks the reconstruction, identities and signs from the saved theta periods. The second recomputes the Dirichlet moments with six orbit representatives per shape. The third uses every assignment.

~~~sh
python3 -IB sixth_contact.py --saved sixth_contact.log | cmp - sixth_contact.log
python3 -IB sixth_contact.py | cmp - sixth_contact.log
python3 -IB sixth_contact.py --full | cmp - sixth_contact.log
~~~

An independent calculation by `six_recheck` used a different choice of the two independent conductances, cumulative products of unit-interval variables for the path tails, and the endpoint determinants in barycentric form. Both finite test frames and the soft derivatives agreed, including the lower checks with one power-seven vertex.
