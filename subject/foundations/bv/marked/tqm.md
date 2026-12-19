# Worldline product and the meaning of anomaly cancellation

At $(H,T)=(0,1)$ two vertices carry $N=n+1$ parallel edges at
loop order $n$. Use the physical heat kernel on the real line and
the primitive odd under reversal of the separation $\tau$,

$$
K_\varepsilon(\tau)=
\frac{e^{-\tau^2/(4\varepsilon)}}{\sqrt{4\pi\varepsilon}},
\qquad
P_\varepsilon^\infty(\tau)=
\frac{1}{2}\operatorname{erf}\left(\frac{\tau}{2\sqrt\varepsilon}\right),
\qquad \partial_\tau P_\varepsilon^\infty=K_\varepsilon .
$$

Summing the $N$ heat-edge positions gives the physical coefficient

$$
N\int_{\mathbb R}(P_\varepsilon^\infty)^{N-1}K_\varepsilon\,d\tau
=\left[(P_\varepsilon^\infty)^N\right]_{-\infty}^{+\infty}
=2^{-N}\big(1-(-1)^N\big).
$$

Here all edges point from the first to the second vertex.
Consequently the [cycle kernel](../heat/README.md) is
$\pi^{n/2}$ for even $n$ and zero for odd $n$.
This argument counts the heat-edge positions before choosing an
auxiliary Wick contraction. Those two choices are independent.

## Which product is measured

Let $\star_{\rm ord}$ denote the ordered worldline product, with
$\mathcal W$ the constant pair contraction acting on two factors
before multiplication. The result of
[Gaiotto, Kulp and Wu](https://arxiv.org/abs/2403.13049), §4,
in the heat convention above reads

$$
A\star_{\rm ord} B
=\mathrm{mult}\circ\exp\left(\frac{\hbar}{2}\mathcal W\right)
 (A\otimes B).
$$

The graded interchange of inputs reverses $\mathcal W$. In the
ordinary bracket the coefficient is the physical coefficient
divided by $N!$, with $N$ contractions. In the [marked product](product.md)
one of the $N$ contractions must be auxiliary. This changes
$1/N!$ to $1/n!$ with $n$ ordinary contractions. Therefore, to
every order,

$$
\begin{aligned}
\{A,B\}_{\mathcal I}
 &=\frac{A\star_{\rm ord} B-(-1)^{|A||B|}B\star_{\rm ord} A}{\hbar},\\
A\star B
 &=\frac{A\star_{\rm ord} B+(-1)^{|A||B|}B\star_{\rm ord} A}{2},\\
A\star_{\rm ord} B&=A\star B+\frac{\hbar}{2}\{A,B\}_{\mathcal I}.
\end{aligned}
$$

Here $k_n=1$, so the binary bracket has no interactions.
The ordered product is associative. For three inputs the three
pair contractions are even constant differential operators,
hence commute, and either parenthesization exponentiates their
sum. With a canonical bosonic pair $q,p$ and $[q,p]_{\rm ord}=\hbar$,

$$
q\star_{\rm ord}p=qp+\frac{\hbar}{2},\qquad q\star p=qp,\qquad
(q\star q)\star p^2-q\star(q\star p^2)=\frac{\hbar^2}{2}.
$$

For an odd interaction the supercharge, curvature and square are

$$
\begin{aligned}
\mathbf QY
 &=\frac{\mathcal I\star_{\rm ord}Y-(-1)^{|Y|}Y\star_{\rm ord}\mathcal I}{\hbar},\\
\mathcal O_{\rm anom}&=\frac{\mathcal I\star_{\rm ord}\mathcal I}{\hbar},\\
\mathbf Q^2Y&=
 \frac{\mathcal O_{\rm anom}\star_{\rm ord}Y-
       Y\star_{\rm ord}\mathcal O_{\rm anom}}{\hbar}.
\end{aligned}
$$

In the last line the two middle terms cancel. This also proves
Leibniz for both products directly. In particular Leibniz alone
cannot imply the quantum master equation.

## A scalar obstruction invisible to observables

These examples use fermion parity, with no further ghost-number
restriction. Take three odd letters $\xi_i$ with ordered
anticommutator $\hbar\delta_{ij}$, where $\delta_{ij}$ is the
orthonormal metric. For $\gamma=\xi_1\xi_2\xi_3$ the three factors
are mutually orthogonal, so the ordinary symbol equals their ordered
product. Moving equal letters together gives

$$
\gamma\star_{\rm ord}\gamma=(-1)^3(\hbar/2)^3,\qquad
\mathcal I=\gamma,\qquad
\mathcal O_{\rm anom}=-\frac{\hbar^2}{8},\qquad
\mathbf Q^2=0 .
$$

If constants are retained there is no formal odd correction in
these fields. Indeed the order-one correction must be closed under
the classical differential $Q_0$, and

$$
Q_0\xi_1=\xi_2\xi_3,\qquad
Q_0\xi_2=-\xi_1\xi_3,\qquad
Q_0\xi_3=\xi_1\xi_2,\qquad Q_0\gamma=0 .
$$

Thus it must be a multiple of $\gamma$. Its classical self-bracket
vanishes and the image of $Q_0$ contains no scalar. At order two
the constant survives. In the reduced integrated quotient this
constant is discarded.

## A removable anomaly with nonzero square

Adjoin $q,p$ and two odd isotropic letters $c,b$ with ordered
anticommutator $\hbar$, orthogonal to the $\xi_i$. Take
$\mathcal I=q^2(\gamma+c)$. All cross terms of $c$ with $\gamma$
cancel, so the classical equation holds and

$$
\mathcal O_{\rm anom}=-\frac{\hbar^2 q^4}{8},
\qquad
Q_0\left(\frac{bq^2}{8}\right)=\frac{q^4}{8},\qquad
\mathbf Q^2p=-\frac{\hbar^2}{8}\partial_q(q^4)
=-\frac{\hbar^2q^3}{2}.
$$

The order-two obstruction class vanishes. The uncorrected square
is nonzero. The corrected action is an exact solution,

$$
\begin{aligned}
\mathcal I_{\rm corr}&=q^2(\gamma+c+\hbar^2 b/8),\\
\mathcal I_{\rm corr}\star_{\rm ord}\mathcal I_{\rm corr}
 &=q^4\left(-\frac{\hbar^3}{8}+\frac{\hbar^2}{8}\hbar\right)=0 .
\end{aligned}
$$

## Replay

```sh
python subject/foundations/bv/marked/verify_tqm.py
```

The [Weyl–Clifford calculation](verify_tqm.py) multiplies odd
basis monomials with bit masks in an orthogonal basis. It tests
all eight symbols of the first example and 128 ordered and
marked Leibniz identities for the corrected action. See
[tqm.log](tqm.log).
