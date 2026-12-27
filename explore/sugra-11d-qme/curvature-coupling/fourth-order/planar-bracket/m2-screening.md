# Which three-stack junctions lie in the screening kernel?

Use the [right endpoint on two M5 sheets](m2-tripled.md) in its original
current normalization. The sheet charges are $Q_A=n_1/a+n_2/b$ and
$Q_B=n_3/c$. The total current $J=A+B$ and the orthogonal current
$K=bA-cB=-D/a$ have levels $1/(bc)$ and $1$, respectively. The
$K$ charge of the junction is
$$
 m=bQ_A-cQ_B=\frac ba n_1+n_2-n_3.
$$
Consider **integral $m$** so that the screening on the combined outgoing
charge space is defined by an ordinary residue. In these Fock spaces
$$
 \boxed{\displaystyle S_0\mathcal O=0\ \text{identically}
 \quad\Longleftrightarrow\quad n_1=0\ \text{or}\ b/a\in\mathbb Z_{>0}.}    \tag{1}
$$
At these values the first occupied level is $\max(0,-m)$.
The relative conformal weight there is $(m^2+|m|)/2$.
The single integer $m$ by itself is insufficient to impose the kernel
condition. With $(a,b,c)=(2,1,-3)$, the stacks $(2,0,2)$ have $m=-1$
but already couple at level zero. The stacks $(0,1,2)$ have the same
$m$ and start at level one.

## Screening current and line action

With $\partial\phi_3=A$ and $\partial\phi_2=B$, take
$$
 S(w)={:}e^{b\phi_3(w)-c\phi_2(w)}{:},\qquad S_0=\operatorname{Res}_{w=0}S(w)\,dw .
$$
This is the orientation of [Gaiotto and Rapčák, (3.33)](https://arxiv.org/pdf/2012.04118v1#page=37)
with the sheets ordered as in [the generator calculation](m2-tripled.md#junction-identities-before-taking-a-matrix-element).
It shifts $(Q_A,Q_B)$ by $(-1/a,1/a)$. The total current commutes
with this field. The residue of the cubic in (5) on $S$ has coefficients
$$
 \begin{aligned}
 [V_{-2},S]&={:}
  \big(-ab^2 A^2+ac^2 B^2+(b^2+bc)A'+(c^2+bc)B'\big)S{:}\\
 &=-a\,\partial{:}(bA+cB)S{:}.
 \end{aligned}
$$
Hence $S_0$ commutes with both generators and with the whole line action.
If $n_1=0$ or $b/a$ is a positive integer, the powers in $S(w)X_h(x)$
are nonnegative integers, starting at $b/h$. At a type 3 endpoint
the contractions give
$$
 S(w)Z(z)=\frac1{w-z}{:}\left(D(z)+\frac a{w-z}\right)S(w)U(z){:}.
$$
The simple pole cancels since $D+aK=0$. These contractions also give
the zero residue with other insertions present by expanding their
regular factors inside the same Wick product. The contour can be moved
past all endpoints and $S_0$ annihilates the neutral vacuum. Only the
screening coordinate needs integer powers.

Conversely, suppose $n_1>0$ and $b/a$ is not a positive integer.
In the [partial assignment formula](m2-tripled.md#determinant-and-first-surviving-state)
strip the coordinate factor $\Phi$ and take the iterated residues
putting all type 3 positions at one chosen type 1 site $x_1$.
The coefficient $\prod_{k=0}^{n_3-1}(-b+ka)$ is nonzero.
The result is a pure creation exponential with relative charges
$b/a-n_3$ at $x_1$ and $b/h_i$ at all other $x_i$.
Acting with $S_0$ on this residual state multiplies it, up to the
charge shift, by the coefficient of $w^{-1}$ in
$$
 (w-x_1)^{b/a-n_3}
 \prod_{i\ne1}(w-x_i)^{b/h_i}
 \exp\left(\sum_{\substack{j>0\\\mathrm{creation\ modes}}}
                    K_{-j} w^j/j\right).
$$
Expand the position factors at infinity. For distinct generic $x_i$
their product is not a polynomial, since the first exponent is
nonintegral or negative. The expansion has at least one strictly
negative power. Its coefficients cannot cancel between different
levels of the creation exponential. Thus $S_0$ acts nontrivially.
For example at $b/a=1/2$ with just two type 1 positions, $m=1$ and
$$
 [w^{-1}]\sqrt{(w-x_1)(w-x_2)}=-\frac{(x_1-x_2)^2}{8},
$$
using the branch with leading term $w$.

## The first state in the kernel

Use the integral translates by the screening charge, with the usual
odd lattice fields. Let $T(z)={:}\exp(-b\phi_3(z)+c\phi_2(z)){:}$
and take $T_{-1}=[z^0]T(z)$ in vertex-algebra mode numbering.
The self exponent of $S$ is one and $S(w)T(z)$ has simple pole
$1/(w-z)$, so
$$
 S_0^2=0,\qquad S_0 T_{-1}+T_{-1} S_0=1.
$$
In charge $m=-l<0$ every kernel vector is therefore in the image
from charge $m-1$. The source has leading screening power $w^{-l-1}$,
so the residue raises oscillator level by $l$. The kernel is empty
below level $l$ and its level $l$ is one-dimensional. In the unit
charge-shift convention the [first determinant](m2-tripled.md#determinant-and-first-surviving-state)
is
$$
 P_l|Q_A,Q_B\rangle
 =(-a)^l l!\,S_0|Q_A+1/a,Q_B-1/a\rangle .
$$
For $m\ge0$ the charge vacuum is itself in the kernel.
This computation takes the **kernel**. On the unrestricted sum of all
integer translates the corresponding cohomology vanishes by the same
anticommutator.

## Surface sector and state count

[Gaiotto and Rapčák, (7.21)–(7.23), (7.45) and Appendix A.2](https://arxiv.org/abs/1703.00982)
identify $Y_{0,1,1}$ with a Heisenberg algebra times the charge-zero
symplectic-fermion algebra. In the above integral bosonization the two
weight-one odd fields are $x=S$ and $y=\partial T$ with charges $1,-1$.
Their mixed double pole is $1/(w-z)^2$. The relative stress tensor is
$$
 T_K=\frac12\big({:}K^2{:}-K'\big),\qquad
 h_K=\frac{m(m+1)}2+\max(0,-m)=\frac{m^2+|m|}2 .
$$
The first term is the charge-vacuum weight and the second the actual
level. With $Q=Q_A+Q_B$ the [right Euler eigenvalue](m2-tripled.md#junction-identities-before-taking-a-matrix-element)
becomes
$$
                  -\frac{bcQ^2+aQ}{2}-h_K .
$$
This retains the background charge term in the line normalization.

For the operator comparison, $A=-(K+cJ)/a$ and $B=(K-bJ)/a$.
After discarding total derivatives under the residue alone,
$$
 V_{-2}=\operatorname{Res}_{w=0}
 \left(\frac{(bc)^2}{3}{:}J^3{:}
 +2bc{:}J T_K{:}
 +\frac{b-c}{3}\left({:}K^3{:}-\frac32{:}K'K{:}+\frac14 K''\right)\right)(w)\,dw .
$$
Both relative fields are in the screening kernel by taking their
simple poles with $S$. In the integral lattice representation the
two odd fields $S,T$ before differentiating have weights one and zero.
The kernel removes the undifferentiated zero mode of $T$ and keeps
the strict negative modes of $x,y$. Thus the relative state space in
charge $m$ is $\mathrm{Sf}^m$. Its character, with $q$ recording relative
weight and $u$ charge, is
$$
 [u^m]\prod_{j=1}^\infty(1+u q^j)(1+u^{-1}q^j).
$$
The least weight comes from filling the first $|m|$ modes of one sign.
The character counts the ambient sector. The computation above proves
that this junction reaches its lowest state.

The [matrix check](m2_screening.py) computes the screening residue on
oscillator monomials, using the shift $K_{-j}\mapsto K_{-j}-w^{-j}$,
and compares the kernel with the two fermion towers through level ten
in thirteen charge sectors. It also checks the determinant against
the shifted vacuum and both homotopy products at low levels.

~~~sh
python3 -IB m2_screening.py | cmp - m2_screening.log
~~~
