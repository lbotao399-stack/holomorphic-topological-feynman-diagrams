# A change of side in a marked chain

Build a [fixed-side chain](fixed_marked.md) of $p\ge1$ vertices
along $BC$. Call the last one $U$. In $UBC$ insert $V$, then
insert the mark in $UVC$. Thus the side changes from $BC$ to $UC$.
The total number of interior vertices is $h=p+2$. Write $I_p$ for
the positive single-disk mass. The original integral including
the disk sign is $(-1)^{h(h+1)/2}I_p$.

**Theorem.** Each $I_p$ belongs to $\mathbb Q+\mathbb Q\pi^2$.
In particular
$$
 \begin{aligned}
 I_1&=1/9072+\pi^2/73728,\\
 I_2&=-11/4032000+\pi^2/2621440,\\
 I_4&=-14561/943977434400000+\pi^2/590413824000 .
 \end{aligned}                                                  \tag{1}
$$
There are six such disks for each size, by the three choices of
the original side and two choices for the turn. Exchanging the
roles of $B,C$ preserves the positive measure in
[the scale formula](marked_blocks.md#a-signed-physical-contribution-in-every-even-size).
At six these add $-6I_4$ to the previously evaluated
$-1/2330808480000$ in the unweighted marked sum. All nine are
part of the 243 successive one-vertex chains. The
[joint moments](turn_joint.md) give every polynomial insertion
for this turn, including the physical sum of face squares. A
[longer final chain](side_change.md) gives bounds on all 27
disks with at most one change of side.

## Attaching an arbitrary continuation

The first reduction applies to any continuation by $n$ successive
one-vertex pieces in $UBC$, final vertex marked. Use the same
positive positions and independent $r_i$ of shape $1/2$ and rate one
as in [the ordered slope proof](fixed_marked.md#ordered-slopes-in-the-triangle).
In the continuation use $UBC$ as unit triangle. Let $s$ be the
barycentric coordinate of the mark towards $U$ there. With the
continuation scales $\lambda_i=s_i^2/(2r_i)$, write $G_B,G_C$ for
its two effective conductances added on $UB,UC$, and set
$$
        K_B=2G_B/s^2,\quad K_C=2G_C/s^2,\quad K=K_B+K_C.
$$
In terms of the bare terminal moment $J_p(n)$ from the
[fixed-side formula](fixed_marked.md#bare-and-terminal-values),
the entire prefix integrates conditionally to
$$
         J_p(n)\,\mathbb E_{\eta}
              (1-K\eta)_+^{\,n+(p+3)/2},
          \qquad \eta\text{ of gamma shape }p/2
                         \text{ and rate one}.                  \tag{2}
$$
Here $x_+=\max(x,0)$. The remaining integration uses the positive
continuation measure without normalizing its mass.

To prove this, its $n$ positions account for the power $A_{p-1}^n$
of the prefix terminal area. All prefix scales acquire the same
multiplier $s^2$. Put $l=p-1$. The decreasing positive prefix
slopes $D_i,E_i$ have just the extra conditions
$$
             D_l>K_B/A_l,\qquad E_l>K_C/A_l
$$
by the two last spokes. Indeed all earlier shared sides are
unchanged. Introduce the gamma variables $q_i$ for $A_i$ as in
[the fixed-side reduction](fixed_marked.md#reducing-a-monomial).
Put $S=\sum_{i=0}^l r_i$, $R=\sum_{i=0}^l r_i\sum_{j\ge i}q_j$,
and $X=A_l^{-1}=1+\sum r_i(D_i+E_i)$.
Subtract $K_B X,K_C X$ from every respective slope. In the new
slopes $X'=X(1-KS)$. The domain requires $KS<1$, and there the
new lists are unrestricted decreasing positive slopes. The
Jacobian to the old slopes is $1/(1-KS)$ by the rank-one update.
The extra exponential factor is $\exp(-KR X)$, so absorb it into
the last gamma variable by $q'_l=q_l+KR/(1-KS)$. Then
$R'=R/(1-KS)$ and $q_l=q'_l-KR'$. The Jacobians cancel exactly.
The only remaining factor relative to the old terminal-moment
integral is
$$
                         (1-KR'/q'_l)_+^{n+2}.
$$
Its positive support implies $KS<1$ since $R'\ge S q'_l$.

After normalizing by $J_p(n)$ the preceding beta calculation
gives $R'/q'_l=\eta/\Phi_p$, with independent $\eta$ as above
and $\Phi_p$ of beta parameters $(n+3,(p-1)/2)$, or constant
one for $p=1$. In fact $\eta=R'\Phi_p/q'_l$ in the last gamma
integration, and the factor $\Phi_p^{-p/2}$ tilts its first
beta parameter to $n+3$. Integrating the positive part by
$\Phi_p=K\eta+(1-K\eta)u$ on $K\eta<1$ gives (2).

## The two-vertex continuation

Let $(x,y,1-x-y)$ be the shares of $V$ towards $U,B,C$.
Write the shares of the mark towards $V,U,C$ as
$(b,(1-b)t,(1-b)(1-t))$. The total $R$ of the two continuation
$r$ variables has gamma shape one, and their first fraction $k$
has beta parameters $(1/2,1/2)$, independently. Put
$\beta=k(1-b)/(b(1-k))$. The original spoke conditions are
$$
 x>\beta t,\qquad 1-x-y>\beta(1-t).
$$
The position measure is $y(1-b)\,dx\,dy\,db\,dt$.
Here $s=bx+(1-b)t$. By successive elimination,
$$
 RK=\frac{1}{s^2}\left(
        \frac{b^2x(1-x)}k+\frac{(1-b)^2t(1-t)}{1-k}\right).
$$
In the second summand only the transfer to the common side
$UC$ is needed. The transfer to $UV$ is included in the
effective outer star.

Set $x=\beta t+(1-\beta)X$, $y=(1-\beta)Y$ and put
$w=b(1-\beta)$, $P=w(1-k)/k$. Thus $X,Y$ run over the unit
triangle, $0<t,w<1$, $P>0$. The inverse uses
$b=w+(1-w)k$ and $k=w/(w+P)$. After the beta measure of $k$
and integration of $Y$, the remaining measure and quadratic
ratio are
$$
 \frac{w^{1/2}(1-w)P^{3/2}(1-X)^2}{2\pi(1+P)^3}
                      \,dw\,dP\,dX\,dt,
 \qquad s=(1-w)t+wX,\qquad
       1+RK=\frac{s+PwX(1-X)}{s^2}.                            \tag{3}
$$
For instance the position Jacobian and its weight give
$(1-\beta)^3Y(1-b)$ before changing $b,k$.

Write $M(m)$ for the integral of $(1+RK)^{-m}$ in (3).
For $m>0$ we have
$$
 \begin{aligned}
 M(m)&=\frac{F(m)}{2\pi(m+5/2)},\\
 F(m)&=\int_{x,y,z>0}
 \frac{(1+x)^{1/2} y^{m+1} z^{m-1/2}}
      {(1+x+y+z)^3(1+y)^{m+5/2}(1+z)^m}\,dx\,dy\,dz .
 \end{aligned}                                                 \tag{4}
$$
Indeed use $u=wX$, $v=w(1-X)$, $l=Puv/(u+v)$ and $s$.
The density in $u,v,l,s$ becomes
$u^{1/2}v^{5/2}l^{3/2}/(2\pi(uv+l(u+v))^3)$ on
$0<u<s,0<v<1-s,l>0$. Divide $u,v,l$ by $s$ and take the
three reciprocals $1+x,y,z$ respectively. Now
$0<s<y/(1+y)$ and the power of $s$ is $m+3/2$.
Integrating it gives (4).

Set $a=p/2$. Since $R$ is independent of (3),
$\eta/(\eta+R)$ has density $a q^{a-1}$ on $(0,1)$. In (2)
substitute $q=u/(1+RK)$, expand $(1-q)^{-a-7/2}$ and integrate
$u$ in the beta integral. With $(x)_j$ the rising product this
gives
$$
  \frac{I_p}{J_p(2)}
   = a\,\mathrm B(a,a+9/2)
     \sum_{j\ge0}\frac{(a)_j(a+7/2)_j}{(p+9/2)_j j!}M(a+j).
                                                               \tag{5}
$$

## Summation by two Gaussian integrals

Write $G(t)=\int_t^\infty x^{1/2}e^{-x}\,dx$ and
$V(m,t)=\int_0^\infty u^{2m-1}e^{-u^2-2u\sqrt t}\,du$.
Then
$$
 F(m)=\frac{2\pi}{\Gamma(m)\Gamma(m+5/2)}
            \int_0^\infty G(t)V(m+2,t)V(m,t)\,dt .
$$
To see this, use the Laplace integral of $(1+x+y+z)^{-3}$
with weight $t^2/2$. The $x$ factor including the constant
exponential integrates to $t^{-3/2}G(t)$. In $V$ replace
$e^{-2u\sqrt t}$ by either of the equivalent expressions
$$
 \frac{u}{\sqrt\pi}\int_0^\infty y^{-3/2}e^{-u^2/y-ty}\,dy,
 \qquad
 \frac{\sqrt t}{\sqrt\pi}\int_0^\infty z^{-1/2}e^{-u^2/z-tz}\,dz .
$$
They agree by inversion and their sum is twice the required
exponential by the Gaussian substitution $\sqrt{ty}-u/\sqrt y$.
Integrating $u$ using the first for $V(m+2,t)$ and the second
for $V(m,t)$ gives precisely the two remaining factors of (4).

In (5) these gamma denominators and $m+5/2$ cancel both numerator
rising products. With $u,v$ the variables of the two $V$ factors,
the coefficient left outside the integral is $a(a+7/2)/\Gamma(p+9/2)$.
The sum in the integrand is
$$
      \sum_{j\ge0}\frac{(uv)^{2j}}{(p+9/2)_j j!}
           =\mathbb E\exp(2uv(2Z-1)),
      \qquad Z\text{ of beta parameters }(p+4,p+4).
$$
Indeed odd powers vanish and the $2j$ moment of $2Z-1$
is $(1/2)_j/(p+9/2)_j$. One can use the even exponential
series throughout by symmetry.

Now set $u=l w$, $v=l(1-w)$, $\sqrt t=l q$, and use
$x=l^2 r^2$ in $G(t)$. We have $0<q<r$. The exponential is
$$
             \exp[-l^2(1-4w(1-w)Z+2q+r^2)] .
$$
The measure before the exponential, excluding the law of $Z$,
is
$4 l^{2p+8} w^{p+3}(1-w)^{p-1}q r^2\,dl\,dw\,dq\,dr$.
Integrate $l$ and expand in $4w(1-w)Z/(1+2q+r^2)$.
The $w,Z$ moments give
$$
 \frac{I_p}{J_p(2)}
 =2a(a+7/2)\mathrm B(p+4,p)\sum_{j\ge0}
    \frac{(p+9/2)_j(p+4)_j^2(p)_j}
         {j!(p+2)_j(p+5/2)_j(2p+8)_j}
                     H(p+j),                                   \tag{6}
$$
where
$$
 H(t)=\int_{0<q<r} \frac{q r^2\,dq\,dr}{(1+2q+r^2)^{t+9/2}} .
$$
All series interchanges above use nonnegative terms.

For $m=t+9/2$ first integrating $q$ gives
$$
 \frac{1}{4(m-1)}
 \int_0^\infty r^2\left[
     \frac{(1+r^2)^{2-m}-(1+r)^{4-2m}}{m-2}
          -2r(1+r)^{2-2m}\right]dr .
$$
The ordinary beta integrations yield
$$
 H(t)=\frac{\sqrt\pi\,\Gamma(t+1)}{16\Gamma(t+9/2)}
  -\frac8{(2t+2)(2t+4)(2t+5)(2t+6)(2t+7)}.
$$
On cancelling factorials in (6), write $B_t=\mathrm B(t+1,3/2)$.
The result is the positive series
$$
 \boxed{\displaystyle
 \frac{I_p}{J_p(2)}
 =2p(p+7)\sum_{t=p}^\infty
   \frac{(t-p+1)_{p-1}}{(t+4)_{p+4}}
     \left(\frac{(t+2)(t+3)}2 B_t-\frac1{t+1}\right).}         \tag{7}
$$

## Finite evaluation

Without the prefactor, call the summand $A(t)B_t+C(t)$, with
$A,C$ the rational functions given by (7). They have only simple
poles, among $-1$ and $-4,\ldots,-p-7$. They decrease at least
as fast as $t^{-3}$. Write their partial fractions with coefficients
$A_j,C_j$ at $-j$. Put $H_0=0$ and
$H_k=\sum_{l=1}^k1/l$ for the harmonic numbers used below.
Since $\sum C_j=0$ the sum of the rational part starting at
$t=0$ is $-\sum C_j H_{j-1}$.

For $S_j=\sum_{t\ge0} B_t/(t+j)$,
$$
     S_1=\pi^2/2-4,\qquad
     2jS_{j+1}=(2j-3)\left(S_j-\frac{2}{3j}\right)+\frac43 .
$$
For the first identity integrate
$-\sqrt{1-x}\log(1-x)/x$ from zero to one, giving the sum of
$(n+3/2)^{-2}$ over $n\ge0$. For the recurrence shift the
index once using $B_{t+1}/B_t=(t+1)/(t+5/2)$ and split the
denominators. The extra sum $\sum B_t/(t+5/2)=4/9$ telescopes.
Terms at $0<t<p$ vanish. Thus the sum in (7) is exactly
$$
          \sum_j(A_j S_j-C_j H_{j-1})-\tfrac23 A(0)-C(0).
$$
This proves the claimed period span and gives (1).

## Checks

The [program](turn_marked.py) derives the rational residues,
tests their reconstruction as rational functions, and computes
the two coefficients in the order $1,\pi^2$. It checks
the six marked disks in the triangle enumeration and
the change of variables at positive rational data.
For an independent arithmetic check before partial fractions,
it sums (6) with outward rounding. The ratio of rising products
in (7) is at most $t^{-5}$, and $B_t<t^{-3/2}$ by comparison
with $\int_0^\infty e^{-t x}\sqrt{x}\,dx$. Thus after $N$
the tail for $I_p/J_p(2)$ is at most
$32p(p+7)/(7N^{7/2})$. The [receipt](turn_marked.json)
gives the resulting bounds and the exact coefficients.

~~~sh
python3 -B turn_marked.py | cmp - turn_marked.json
~~~
