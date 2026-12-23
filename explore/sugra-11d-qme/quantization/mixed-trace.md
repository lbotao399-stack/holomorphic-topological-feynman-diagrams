# The cubic residue as a trace over two roots

The [cubic residue test](mixed-cubic.md) in normalized exterior degree zero has an equivalent form using only scalar jets. It applies before or after taking the kernel of the tangential differential. In particular it gives a second description of the kernel of $M_3\to M_4$ in the [support sequence](mixed-strata.md).

## Total derivative coordinates

Let $X$ be the coefficient of $x=c_{2,0}$ in the scalar differential on commuting letters. Set
$$
 u_{j,k}=X^k b_{j,2},\qquad j,k\ge0,\qquad
 A=u_{0,0},\quad \beta=u_{0,1}=7B,\quad \gamma=u_{0,2}.
$$
These are polynomial coordinates. Indeed the [moment rule](mixed-regular.md#the-finite-differential) gives
$$
 Xb_{j,r}=(2j+2r+3)b_{j,r+1}
             +\text{products of at least two commuting letters}.
$$
The operator $X$ raises scaling $S$ by three and $W$ by two. Every commuting letter has strictly positive $S$. Thus at fixed $S$ the change of variables is diagonal and invertible modulo polynomials in lower scalings. In these coordinates $Xu_{j,k}=u_{j,k+1}$ exactly.

Let $G$ be a polynomial in the jets other than $A$, allowing $\beta^{-1}$. Give the jets values $u_{j,k}=u_j^{(k)}(t)$ by using arbitrary formal series
$$
 u_0(t)=(t^2-z^2)g(t),\qquad u_j(t)=g_j(t)\quad(j\ge1),
                  \qquad g(0)\ne0 .
$$
Here $t,z$ are independent test variables. Denote the two evaluations by $G(z),G(-z)$, using $t=z,-z$ respectively. Then
$$
 \boxed{G\ \text{lies in the cubic residue image}
  \quad\Longleftrightarrow\quad
                  G(z)+G(-z)\in\mathbb C[[z]]
                       \ \text{for every such choice}.}
$$

## Proof

The residue of $x A^{-p}F$ with $F$ independent of $A$ is
$$
 \frac{1}{(p-1)!}
       \left(\beta^{-1}X\right)^{p-1}\left(\frac{F}{\beta}\right).
$$
In fact the [elimination](mixed-cubic.md#elimination-at-the-cubic) differentiates only in these remaining jets. There is no $A$ in their $X$ derivatives. Evaluated at either root this is the residue in $t$ of $F\,dt/u_0(t)^p$, by changing the local coordinate to $u_0(t)$. The sum of the two residues is regular in $z$. To see this, expand $(t^2-z^2)^{-p}$ first in $z^2/t^2$ and take the coefficient of $t^{-1}$ after multiplication by $F/g(t)^p$. For a polynomial numerator the identity with the sum follows by partial fractions, and for a formal series it follows coefficient by coefficient. The same argument applies with $\gamma^{-1}$ allowed in $F$ since $u_0''(0)$ is a unit at $z=0$.

Conversely first allow $\gamma^{-1}$. If $G$ has highest $\beta$ pole $m>1$ even, the leading term in the sum at $z^{-m}$ is twice the numerator at the limiting jets divided by $(2g(0))^m$. These jets are independent since $u_0^{(k)}(0)=k(k-1)g^{(k-2)}(0)$ at $z=0$ for $k\ge2$. Thus the leading numerator would be zero. If $m=2p-1$ is odd, the displayed residue with $F$ independent of $\beta$ has leading coefficient
$$
       \frac{(-1)^{p-1}(2p-3)!!}{(p-1)!}\gamma^{p-1}F
$$
at $\beta^{-m}$. This recovers $F$ after division by the indicated power of $\gamma$. Subtract the entire residue. The trace stays regular, so descent in $m$ recovers all inputs through the simple pole $F_1/\beta$. The recovered $F_p$ are independent of $\beta$ for $p>1$, and $F_1$ is polynomial in $\beta$.

It remains to remove the inversion of $\gamma$. Suppose some $F_p$ has pole order $l_p>0$ there with leading numerator $f_p$. The highest $\gamma$ pole in its residue has order $l_p+p-1$ and coefficient
$$
      \frac{(-1)^{p-1}(l_p)_{p-1}}{(p-1)!}
                   \beta^{-p} u_{0,3}^{p-1} f_p ,
$$
where $(l_p)_{p-1}$ is the rising factorial. All $p-1$ derivatives must hit the inverse power of $\gamma$. At the largest such pole across the recovered inputs the terms for distinct $p>1$ have distinct $\beta$ powers, and the term from $p=1$ uses only powers at least $-1$. None can cancel. Since the original $G$ is regular at $\gamma=0$, every $F_p$ is regular there, proving the converse.

## Finite coefficient test

The cubic weight of $u_{j,k}$ is $3j+k-1$. Its scaling minus three times this weight is $5(1-j)$. Write $w$ for the cubic weight of $G$ and $d_0=(3w-S)/5$. In one monomial $\beta^{-m}F$ with $F$ independent of $A,\beta$ we have
$$
          m=d_0+\sum_{u_{j,k}\text{ in } F}(1-j).
$$
Count all occurrences. For the two-exterior problem at scalar scaling $5T$ and $W=4T-2+h$,
$$
 w=\frac{5(T-1)}{2}+\frac{5h}{4},\qquad
 d_0=\frac{T-3}{2}+\frac{3h}{4},\qquad
 d=w+d_0=3T-4+2h .
$$
At a root the product $z^dG(z)$ is regular. Indeed write $g_l=[t^l]g$ and $g_{j,l}=[t^l]g_j$. For $l^{\underline k}=k!\binom lk$ the factors at $t=z$ satisfy
$$
 \begin{aligned}
 \beta/z&=2g(z),\\
 z^{k-2}u_{0,k}
   &=\sum_{\substack{l\ge k-2\\\text{Taylor orders}}}
      \left((l+2)^{\underline k}-l^{\underline k}\right)g_l z^l\quad(k\ge2),\\
 z^{4j+k-2}u_{j,k}
   &=\sum_{\substack{l\ge k\\\text{Taylor orders}}} l^{\underline k}g_{j,l}z^{4j+l-2}\quad(j\ge1).
 \end{aligned}
$$
The powers used on the right of a monomial add to $d$. For positive odd $T$ the trace criterion requires precisely
$$
                 [z^l]\,z^dG(z)=0
        \qquad(1\le l<d,\quad l\ \text{odd}).
$$
These are polynomial identities in independent jets after clearing powers of $g(0)$. One can set $g(0)=1$ by rescaling every $u_j$ with the power $1-j$ of a common constant.

The [replay](mixed-trace.py) enumerates every scalar monomial for $0\le w\le10$ and $-1\le d_0\le3$. For even $d$ it tests the even coefficients below $d$. It computes the rank over $\mathbb F_{1009}$ directly from the two-root substitutions and compares the nullity with the independently counted normalized Laurent inputs. All [55 comparisons](mixed-trace.log) agree. The tangential invariance equations are additional constraints.
