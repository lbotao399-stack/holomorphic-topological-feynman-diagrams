# Lowest homogeneity of the three-species wavefunction

Consider the [three M2 stacks](m2-tripled.md) with $n_1>0$ and
generic $b/a$. Use the same pair powers $\Phi$ as in that calculation.
Within the following space the least homogeneous degree **relative to
$\Phi$** is $-n_3$, and the space in this degree is one-dimensional.

* Write a state as $\Phi F$, where $F$ is rational, symmetric among
  positions of each species, regular away from $z_r=x_i$ and with
  at most simple poles there. Take regularity here on the affine chart,
  with arbitrary polynomial growth at infinity.
* At a pair of unlike weights $h_i,h_j$ write the two positions as
  $u_i,u_j$. Hold $(h_j u_i+h_i u_j)/(h_i+h_j)$ fixed. Require zero
  constant coefficient of $\Phi F$ in $u_i-u_j$. This includes pairs
  of types 1 and 2, whose inverse difference is already in $\Phi$.

These are the simple-pole conditions of [Berest and Chalykh,
(5.4) and Lemma 5.1](https://arxiv.org/abs/2002.08691) in the chosen
branches. The claim concerns this space of functions, without a condition
on the behavior of each individual position at infinity.

## Stability under the line algebra

Multiplication by the longitudinal moment $t_{0,n}$ preserves these
conditions since its derivative by $h_i\partial_{u_i}-h_j\partial_{u_j}$
vanishes at equality. For the [Hamiltonian](m2-rigidity.md) the pair
part normal to an unlike collision at $v=u_i-u_j$ is
$$
 (h_i+h_j)(\partial_v^2-2/v^2).
$$
It kills $v^{-1}$ and $v^2$ and sends $v$ to $-2/v$. All other potentials
are regular at a generic point of this diagonal and their first normal
derivative vanishes there. Indeed the derivative of the two terms
coupling the pair to a third particle cancels since $h_i,h_j$ cancel
their respective denominators. Thus there is no constant term in the
output. At a same-species collision the chosen power $v^g$ obeys
$g(g-1)=-\sigma_3/h_i^3$ and the remaining local factor is even.
There is no extra pole. These divisorial tests suffice for the rational
factor. By the raising relation all $t_{p,q}$ preserve the space.

## Polynomial coefficients after partial fractions

Put
$$
 P=F\prod_{r,i}(z_r-x_i).
$$
This is a polynomial. We show that when $x_i,x_j$ and any $k$ of
the type 3 positions coalesce, $P$ vanishes to order at least $k$
in their differences. Use $\delta=x_i-x_j$ and $v_r=z_r-x_i$ for
the selected differences, holding all other positions generic.
Let $P_m$ be the first nonzero homogeneous Taylor term in these
$k+1$ differences, and factor $P_m=\delta^s G$ with $G|_{\delta=0}$
nonzero.

For each selected $r$ the missing constant term at $v_r=0$ says
to take the derivative $h_i\partial_{x_i}-c\partial_{z_r}$ of
$v_r\Phi F$ and set $v_r=0$. After stripping the pair factors
other than $P$, the only pole along $\delta=0$ at generic other
$v$ is
$$
 \frac{c-ab/h_j}{\delta}P.
$$
The two contributions come from $(z_r-x_j)^{-1}$ and
$(x_i-x_j)^{-ab/(h_i h_j)}$. The other singular coefficients
in the homogeneous equation have only $v_t$ denominators for
$t\ne r$. Consequently the coefficient of $\delta^{s-1}$ in the
degree $m-1$ equation is
$$
  \big(s h_i+c-ab/h_j\big)\,G|_{\delta=v_r=0}=0 .
$$
For $h_i,h_j\in\{a,b\}$ this prefactor is nonzero at generic $b/a$.
For a fixed stack it suffices to test $0\le s<k$ in an attempted
degree $m<k$. Every $v_r$ must therefore divide $G|_{\delta=0}$,
contradicting $m<k$. This proves the bound.

Expand $F$ in the separate bases $z_r^p$ for $p\ge0$ and
$1/(z_r-x_i)$ for the pole parts. To extract a coefficient first
take the specified residues. If $k$ residues use $x_i$ or $x_j$,
their denominators introduce exactly $k$ factors of $x_i-x_j$ up
to sign. The bound just proved cancels them, also when several
residues use the same position. The remaining polynomial parts are
obtained at infinity by expanding monic denominators, which introduces
no further $x$ poles. Thus every coefficient is polynomial in the
$x_i$. Its contribution to degree is nonnegative. The least possible
degree of the basis is $-n_3$, requiring one pole at every position.

## Uniqueness in the lowest degree

At degree $-n_3$ let $C_{i,R}$ be the constant coefficient with one
chosen slot at site $i$ and the other slots assigned by $R$. Let $m_j$
count the assignments in $R$ to site $j$. For this chosen position
$z_r$ write $F_i$ for its residue at $x_i$. The constant-term test reads
$$
 h_i\partial_{x_i}F_i
 -ab\sum_{\substack{j\ne i\\\mathrm{other\ sites}}}
   \frac{F_i/h_j-F_j/h_i}{x_i-x_j}
 -a\sum_{\substack{s\ne r\\\mathrm{other\ type\ 3\ positions}}}
   \frac{F_i}{z_s-x_i}=0 .
$$
Double poles exclude repeated assignments to a type 2 site since
their coefficient is $(h_i-a)C_{i,R}$. For two different sites use
$$
 \frac1{(z_s-x_i)(z_s-x_j)}=
 \frac{1/(z_s-x_i)-1/(z_s-x_j)}{x_i-x_j}.
$$
The simple terms give
$$
 \left(\frac{b}{h_i}-m_i\right)C_{j,R}
   =\left(\frac{b}{h_j}-m_j\right)C_{i,R}.
$$
Since a fixed type 1 site has no bound at generic ratio, moving all
slots to it determines every coefficient. They are exactly the
[assignment products](m2-tripled.md#the-coefficient-for-arbitrary-stack-sizes)
up to an overall constant.

Conversely these products satisfy the residue equations. At a type 1
and type 2 collision the remaining condition on $F$ follows from
$h_i\partial_{x_i}-h_j\partial_{x_j}$ acting on the coefficient of
$t_1\cdots t_{n_3}$ in
$$
 (-a)^{n_3}\prod_i
 \left(1+\sum_{\substack{r\\\mathrm{type\ 3}}}
             \frac{t_r}{z_r-x_i}\right)^{b/h_i}.
$$
The $t_r$ are commuting coefficient variables. The two derivatives
of the logarithm agree after multiplying by the corresponding weights
and setting $x_i=x_j$. The other pair powers in $\Phi$ satisfy the
same test. Thus (2) realizes the least degree and is nonzero by the
residue with all assignments at one type 1 site. Since $t_{p,q}$
changes coordinate degree by $q-p$, every $p>q$ annihilates it.
This proof uses no Fock-space projection. The null identities
continue in the parameters after division by $\Phi$, whereas the
generic uniqueness argument has excluded exceptional ratios.
