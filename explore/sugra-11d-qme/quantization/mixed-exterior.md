# The seventh order on the map-rank-four open in frame degree zero

At $T=11$, principal weight $55$ and degree $23$, **the entire frame-degree-zero component of the absolute obstruction on the map-rank-four open vanishes**. In particular the [relative image](mixed-gluing.md) on this open is zero at seventh order. For unrestricted absolute inputs the other frame degrees need separate tests. The argument below also removes exterior count eleven at frame degree seven.

The [two-exterior calculation](mixed-laurent.md) handles count two. In degree zero of the frame the only larger counts needed are six and ten. Indeed the [excess table](mixed-support.md) requires $2\bmod4$ and the fourteen smallest exterior excesses already sum to $58>40$.

## A pole test at arbitrary exterior count

Use $A=b_{0,2}$, $B=b_{0,3}$ and $x=c_{2,0}$ as in the [one-exterior elimination](mixed-laurent.md#elimination-of-the-other-exterior-columns). Suppose the regular target has exterior count $n$, excess $4T-4+h$ and scaling $5T$. We test the kernel of its punctured restriction. In the cases below the punctured group is zero already, by the [vertical coordinate comparison](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex). By the exact sequence it suffices to remove the Laurent quotient group at count $n-1$ and excess $4T-3+h$.

Take a quotient cocycle with highest pole $p\ge1$. The $p+1$ equation says that the highest coefficient is killed by multiplication by $xB$. Since $B$ is a nonzero divisor on the exterior algebra, the leading term is $A^{-p} x f$. For $p>1$ we can remove the terms of $f$ divisible by $B$ using the differential of a multiple of $A^{1-p}$. Write $D_p$ for the scalar differential with
$$
 x=A=0,\qquad B=0\quad\text{only if }p>1.
$$
These substitutions define a differential. Indeed $Dx=9A x c_{3,0}$ and $DA=7x B+6c_{3,0}A^2$. Modulo $A$ one has $DB=9x b_{0,4}$ by the moment formula. The coefficient of $x$ at pole $p$ now says
$$
 D_p f=0,\qquad
 \#\{\text{exterior letters in } f\}=n-2,\qquad
 \sum e=4T+h,\quad \sum S=5T+3+2p .
$$
The possible pole-raising terms from lower coefficients contain $B$. They disappear in the displayed test for $p>1$, and are absent for $p=1$.

If $f=D_p g$, the differential of $-A^{-p}xg$ removes the leading term modulo $B$ without introducing any higher pole. Remove the residual $B$ term as above. Repeating to pole one proves sufficiency of the individual tests. This direction does not require degeneration of a pole spectral sequence.

For $p>1$ all remaining commuting letters have $S-2e\le0$. On the exterior letters $c_{u,v}$ other than $x$ this difference is $9-3u-4v$. Its nine largest values, in descending order, are
$$
 0,-1,-3,-4,-5,-6,-7,-8,-9 .
$$
For $n=6,h=0,T=11$ the first four sum to $-8$, so $58+2p\le88-8$ and $p\le11$. For $n=10,h=0$ the first eight sum to $-34$, excluding $p>1$. For $n=11,h=7$ the first nine sum to $-43$, again excluding $p>1$.

## Exact ranks

The [scalar moment](mixed-regular.md#the-finite-differential) never lowers the number $L$ of commuting letters. In the following rows the $L$-preserving map already suffices. All ranks are lower bounds over $\mathbb F_{1009}$, with the incoming and outgoing maps composed to zero by the scalar differential. The reduction uses invertible denominators. The input has one fewer exterior letter and excess one higher than the middle. For the output reverse both shifts.

| $n$ | $h$ | $p$ | Input | Middle | Output | In rank | Out rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0 | 11 | 85 | 1 | 0 | 1 | 0 |
| 6 | 0 | 10 | 271 | 6 | 0 | 6 | 0 |
| 6 | 0 | 9 | 781 | 27 | 0 | 27 | 0 |
| 6 | 0 | 8 | 2,039 | 102 | 0 | 102 | 0 |
| 6 | 0 | 7 | 4,829 | 335 | 2 | 333 | 2 |
| 6 | 0 | 6 | 10,338 | 977 | 13 | 964 | 13 |
| 6 | 0 | 5 | 19,924 | 2,559 | 57 | 2,502 | 57 |
| 6 | 0 | 4 | 34,470 | 6,006 | 208 | 5,798 | 208 |
| 6 | 0 | 3 | 53,760 | 12,611 | 653 | 11,960 | 651 |
| 6 | 0 | 2 | 75,968 | 23,675 | 1,796 | 21,893 | 1,782 |
| 10 | 0 | 1 | 2,525 | 17 | 0 | 17 | 0 |
| 11 | 7 | 1 | 22,033 | 228 | 0 | 228 | 0 |

For $n=6,h=0,p=1$ use the $L$-preserving differential at each $L<6$ and keep the full differential for $L\ge6$. This is an associated graded test since $L$ never decreases. Within each of the two parts use the [filtered rank algorithm](mixed-regular.md#ranks) with degree $16L+\#B$. This degree never decreases, as $D_1 B=0$. The extra two ranks are certified by eliminating the already independent columns of the degree-preserving part.

| $L$ | Input | Middle | Output | Preserving in | Preserving out | Extra in | Extra out |
|---|---:|---:|---:|---:|---:|---:|---:|
| Below six | 171,330 | 76,192 | 8,946 | 67,330 | 8,862 | 0 | 0 |
| At least six | 137,209 | 119,485 | 38,195 | 83,964 | 34,493 | 989 | 39 |

In particular $83964+34493+989+39=119485$. The eleven pole tests at $n=6$ account for all $241976$ normalized middle coordinates. No other pole occurs.

[Generator](mixed-exterior.py), [rank implementation](mixed-regular.cpp), [replay](mixed-exterior.sh), [output](mixed-exterior.log). The generator arguments are $T,n-1,p,h$ and the optional split mode. It enumerates the exterior indices in increasing order and the commuting letters with multiplicities. The only remaining negative excess is $-1$, so the required individual excess is at most $4T+h+2$.

~~~sh
bash mixed-exterior.sh | cmp - mixed-exterior.log
~~~
