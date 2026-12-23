# Closed coefficients of the dependent Laurent moments

In the [moment coordinates](mixed-regular.md#the-finite-differential), $M_{r,j+r}=b_{j,r}$ for $j\ge0$ and $r\ge2$. Put $\alpha=3/2$ and use the same rising factorial as in the moment formula. The entries with negative first shift are given directly by the independent letters. For $l\ge1$, write $m_{j,i}$ for the multiplicities of the letters $b_{j,i}$ with $j\ge0,i\ge2$, and $n$ for the sum of the multiplicities. The coefficient in $M_{r,r-l}$ of that monomial vanishes unless
$$
       \sum_{\substack{j\ge0,\ i\ge2\\ \text{letter types}}}i m_{j,i}=r,\qquad
       \sum_{\substack{j\ge0,\ i\ge2\\ \text{letter types}}}j m_{j,i}=n-1-l .
$$
Under these conditions the coefficient is
$$
 \boxed{\displaystyle
 \frac{r!}{(\alpha-l)_r}
   (\alpha-l)\binom{\alpha}{l}l(n-2)!
   \prod_{j,i}\frac{1}{m_{j,i}!}
       \left(\frac{1}{\alpha}\binom{-\alpha}{j}
                     \frac{(\alpha+j)_i}{i!}\right)^{m_{j,i}} .}
 \tag{1}
$$
In particular $n\ge l+1$. This formula replaces the recursive inversion of the potential in the [generator](mixed-closed.py).

## Inverting the radial potential

Let $Q(x,y)$ be the inverse of $q\mapsto q+P(q,y)$, in the radial variable only. Here $x$ is the argument of that inverse. Expand in $y$ first, so fractional powers of $Q$ are defined by the binomial series at $Q=x$. Define $d_j(y)$ by
$$
            Q(x,y)^\alpha=x^\alpha+
                       \sum_{j\in\mathbb Z} d_j(y)x^{j+\alpha-1}.
$$
Lagrange inversion gives
$$
 Q^\alpha=x^\alpha+\sum_{k\ge1}
     \frac{(-1)^k\alpha}{k!}\partial_x^{k-1}
                    \big(x^{\alpha-1}P(x,y)^k\big).
$$
At fixed positive $y$ degree the sum over $k$ is finite. Extracting a fixed $x$ coefficient then uses finitely many terms. Comparing the coefficient of $x^{j+\alpha-1} y^r$ with the [moment formula](mixed-regular.md#the-finite-differential) gives
$$
                    [y^r]d_j=\frac{(\alpha+j)_r}{r!}M_{r,j+r}.
$$
Indeed differentiating a term with $x$ exponent $j+k-1$ in $P^k$ produces the factor $(\alpha+j)_{k-1}$. Negative shifts with $j+r<0$ do not occur.

Factor $Q=(x+t)V$ with $t=-P(0,y)$ and $V$ a unit in the regular power series ring. This follows from $Q(P(0,y),y)=0$ and $Q(x,0)=x$. Since $\alpha=3/2$, the terms $d_j$ with $j<0$ contribute only powers $x^{-2}$ and lower after multiplication by $(x+t)^{-\alpha}$. Thus the coefficient of $x^{-1}$ in
$$
            (x+t)^{-\alpha}\left(x^\alpha+
                     \sum_{j\ge0}d_j x^{j+\alpha-1}\right)
$$
is zero, and its nonnegative powers give exactly $V^\alpha$. Writing $g_j=\binom{-\alpha}{j}/\alpha$, the first identity reads
$$
                       t=\sum_{j\ge0}g_j d_j t^j .
$$
The second identity, after multiplication by $(x+t)^\alpha$, gives
$$
 d_{-l}=(\alpha-l)\binom{\alpha}{l}
       \left(\frac{t^{l+1}}{l+1}
               -\sum_{j\ge1}\frac{j g_j}{j+l}d_j t^{j+l}\right).
$$
For the coefficient of $d_j$ the finite convolution is
$$
 \sum_{k=0}^{j-1}\binom{-\alpha}{k}\binom{\alpha}{j+l-k}
 =-\frac{j(\alpha-l)}{\alpha(j+l)}
                  \binom{-\alpha}{j}\binom{\alpha}{l}.
$$
To check it, multiply the summand by $k(\alpha-j-l+k)$ and take the forward difference. The result is $-\alpha(j+l)$ times the original summand.

## Extracting one monomial

Take $d_j$, $j\ge0$, as independent series. Differentiating the last expression and using the equation for $t$ yields
$$
 \frac{\partial d_{-l}}{\partial d_j}
     =(\alpha-l)\binom{\alpha}{l}\frac{l}{j+l}g_j t^{j+l}.
$$
To extract terms of degree $n-1$ in the independent series, replace $t$ in the implicit equation by the solution of $t=u\sum_{j\ge0}g_j d_j t^j$. Lagrange inversion gives
$$
 [u^{n-1}]t^{j+l}
 =\frac{j+l}{n-1}[v^{n-1-j-l}]
             \left(\sum_{i\ge0} g_i d_i v^i\right)^{n-1}.
$$
This formula also holds when $g_0d_0$ is a nonunit, by the polynomial coefficient identity. The multinomial expansion and restoration of the differentiated occurrence now give $(n-2)!$ divided by the product of multiplicity factorials. Inserting $[y^i]d_j=(\alpha+j)_i b_{j,i}/i!$ proves (1).

Run `python3 -IB mixed-closed.py --check` to compare all 238 moments with $2\le r\le18$ and $0\le m\le r+3$ against the independent recursion over $\mathbb F_{1009}$.
