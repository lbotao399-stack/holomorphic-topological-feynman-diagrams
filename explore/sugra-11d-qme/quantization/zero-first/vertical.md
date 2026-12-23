# Additional vanishing layers at high order

Use the [terminal calculation](deep.md) with $m=2k+4$, $T=2k-3=m-7$ and
$$
                   M_s=\binom{s+6}{5}-(s+2).
$$
Let $I_s$ be the image in ordinary degree $T+12$ and principal weight $5T$ from support at $F_0=\cdots=F_s=0$. We give a stronger test on the **actual image**. For any positive integer $C$, put
$$
 B_C=\sum_{\substack{h\ge1,\ z'\ge0\\
                      \text{horizontal and vertical derivative counts}}}
         \binom{h+3}{3}\max(0,C+1-4h-2z') .
$$
Then
$$
             C M_s>(2C+10)m-45+B_C
                \quad\Longrightarrow\quad I_s=0.               \tag{1}
$$
Write $r=r(k)$ for the first order with $M_r\ge3m-2$, as in the [zero-pencil tests](../README.md#inside-the-five-points-at-the-zero-pencil). This implies
$$
 \begin{aligned}
 I_{r-\lfloor r/15\rfloor}&=0 &&(r\ge17),\\
 I_{r-\lfloor r/14\rfloor}&=0 &&(r\ge43).
 \end{aligned}                                                  \tag{2}
$$
In particular the preceding layer $I_{r-1}$ already vanishes at every $k\ge4385$. All successive quotients starting with any vanishing image vanish as well. The smaller supports here impose more equations, so this leaves the layers with **fewer** vanishing jets to be tested.

## Counting exterior jets with their spatial weights

Use the commuting family $dz\wedge dR$ with $\deg R\le s+1$. As in [the slot calculation](deep.md#a-commuting-family), the ordinary representative after the last residue is a product of the $M_s$ odd actions. Insert five translations. No action can hit them. The remaining slots are vector fields differentiated at least once and closed forms, since the translation exterior line is already full.

Take the weight-zero component under the volume-preserving torus acting with weights $-4$ on the coordinate $z$ and $1$ on each horizontal coordinate. This does not change the ordinary cohomology class. The torus generator is a linear vector field, so its action is the commutator of the differential with insertion. The five translations have total weight zero. In particular a surviving term can be counted in this fixed frame, before any averaging over other frame choices.

For an individual monomial after the actions, let $v$ count vector slots receiving two or three actions, $b$ count all other vector slots and $w=m-v-b$ count the two-form slots. Let $g$ of the form components have a $dz$ index. Any such component can occur only on an untouched slot, since a first action wedges the input with $dz\wedge dR$. Thus
$$
                   M_s\le3v+b+2(w-g)=2m+v-b-2g.                 \tag{3}
$$
Each of the $v$ slots uses only the vertical component $Yz$ of its input and takes at least one horizontal derivative of it. This follows from the explicit second action, containing $dz\wedge d(Yz)$. These $v$ scalar Taylor letters must all be distinct, since they are exterior. Keeping the divergence relation cannot increase the number of such monomials.

Let $J$ count all spatial derivatives and $J_h$ the horizontal ones in the $m$ slots. Their total principal weight is $5T+10$, so
$$
                      2J=6m-25+v+b .
$$
For the torus calculation the excess of covariant over contravariant indices is $J+2w-v-b=5(m-5+w)/2$. Hence the horizontal excess must be $2(m-5+w)$. If $b_h\le b$ of the other vector components are horizontal, the horizontal excess also equals $J_h+2w-g-b_h$. Consequently
$$
                  J_h=2m-10+b_h+g\le2m-10+b+g .
$$
For each of the $v$ exterior scalar letters let $h,z'$ count its horizontal and vertical derivatives. The other $b$ vectors require at least $b$ derivatives. It follows that
$$
 \begin{aligned}
 \sum_{\text{exterior scalar letters}}(2h+2z'-1)&\le6m-25-b,\\
 \sum_{\text{exterior scalar letters}}(4h+2z'-1)&\le10m-45+b+2g .
 \end{aligned}
$$
At a fixed $h,z'$ there are $\binom{h+3}3$ scalar derivatives. Hence the second sum is at least $Cv-B_C$. Combining with (3) gives
$$
 C(M_s-2m)\le10m-45+B_C-(C-1)(b+2g).
$$
This proves (1) by the injective [five-translation comparison](../../curvature-coupling/third-order/constant-forms/tower/translation.md). It bounds the ordinary image without assuming vanishing of the Laurent cohomology itself.

## Uniform ranges

For $r\ge17$, $m\le(M_r+2)/3$. Set $s=r-\lfloor r/15\rfloor$ for $17\le r\le42$, and $s=r-\lfloor r/14\rfloor$ from $43$ onwards. For $17\le r\le105$ the [integer check](vertical.py) verifies
$$
                 3(2s+5) M_s>
                  (4s+20)(M_r+2)+3(B_{2s+5}-45).
$$
For $r\ge106$ take $C=171$, $B_C-45=95\,096\,691$. Since $s\ge13r/14$,
$$
 M_s\ge(13/14)^5\binom{r+6}{5}-(r+2),\qquad
 M_r+2\le\binom{r+6}{5}.
$$
The sufficient inequality
$$
 \big(513(13/14)^5-352\big)\binom{r+6}{5}
        >513(r+2)+3\cdot95\,096\,691
$$
holds at $106$ by integer arithmetic and thereafter since the binomial divided by $r+2$ increases. This proves both conclusions of (2) by monotonicity. The threshold $k=4385$ follows from $M_{16}=26\,316$ and $3m-2=6k+10$.

More generally, fix $0<\theta<1$ with $3\theta^5>2$ and take an integer $C>10/(3\theta^5-2)$. The same estimate with $s=\lceil\theta r\rceil$ gives $I_s=0$ whenever
$$
      (3C\theta^5-2C-10)\binom{r+6}{5}
        >3C(r+2)+3(B_C-45),
$$
in particular for all sufficiently large $r$. Run `python3 -IB vertical.py | cmp - vertical.log` for the finite range, the endpoint and individual additional orders from (1).
