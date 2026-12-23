# Six exterior letters in the degree-seven insertion

Take the [closed insertion](mixed-insertion.md) in frame degree seven. Its scalar complex on the fixed frame has scaling $45$ and excess $40$. The punctured group is zero in this excess. To exclude regular cohomology in exterior count six, it suffices to prove exactness at count five in the Laurent quotient. The [normalized differential](mixed-normal.md) lowers these counts by one on the quotient. Thus the middle coefficient at pole $p$ has four distinct exterior letters $c_{u,v}$ other than $x=c_{2,0}$ and $L$ commuting letters $b_{j,r}$ other than $A=b_{0,2}$. For $p>1$ we also exclude $B=b_{0,3}$. In the [weight table](mixed-support.md) the constraints on the coefficient are
$$
                  \sum_{\mathrm{letter\ occurrences}}e=44,\qquad \sum_{\mathrm{letter\ occurrences}}S=48+2p.
$$

## Bounds on the signed degree and pole

Evaluate $3e/2-S$ on the coefficient. Each commuting letter contributes $2j-2$ and each exterior letter contributes $2(u+v)-11/2$. With sums over letter occurrences this gives
$$
 L-p=\sum_{\mathrm{commuting\ factors}}j+\sum_{\mathrm{exterior\ factors}}(u+v)-20\ge -6.
$$
Indeed the four smallest $u+v$ are $3,3,4,4$. Taking $S-e$ instead and using $j+r\ge3$ gives
$$
 3L\le\sum_{\mathrm{commuting\ factors}}(j+r)=2p-4+\sum_{\mathrm{exterior\ factors}}u+\sum_{\mathrm{commuting\ factors}}j\le L+p+16,
 \qquad 2(L-p)\le 16-p.
$$
Thus $L-p\le7$.

At $p>1$ use $S-2e$. No commuting letter contributes positively, and the four largest exterior values are $0,-1,-3,-4$. Hence $48+2p\le 88-8$, or $p\le16$. Also each commuting letter now contributes at least six to $S$ and the four smallest exterior scalings sum to $-2$. Consequently
$$
 6L-2\le48+2p,\qquad 4p\le50-6(L-p).
$$
In particular $p\le14$ at signed degree at least $-1$ and $p\le12$ at nonnegative signed degree.

## Exact ranks

Use the [overlapping intervals](mixed-normal.md#overlapping-signed-intervals) over $\mathbb F_{1009}$. For each signed degree below zero, take both maps preserving signed degree and keep poles through nineteen. At degrees zero through three use the preserving map for the outgoing rank, keeping poles through twelve. At degrees four through seven use the transposed outgoing map on the interval $[4,9]$ with poles through fifteen. For incoming ranks at degrees zero through five, take $[-1,5]$ with poles through fifteen. At degrees six and seven the leading pivots in the outgoing calculation already give the needed incoming bounds. Every interval contains the full middle space in its signed degrees, by the pole inequalities. Omitting any higher source poles cannot increase the incoming bound. The pole never increases under the normalized differential. On each interval the middle calculation therefore retains all intermediate substitutions.

The [dimension check](mixed-six.py) multiplies the exterior and symmetric power characters independently of the matrix generation. The only negative remaining excess is $-1$ on $c_{3,0}$. Thus every individual excess is at most $45$, and all powers of $B$ can be reinserted at pole one after enumerating the other commuting letters.

| Signed degree | Middle dimension | Incoming | Outgoing |
|---:|---:|---:|---:|
| -6 | 330 | 330 | 0 |
| -5 | 2,027 | 2,027 | 0 |
| -4 | 7,288 | 7,222 | 66 |
| -3 | 18,886 | 18,110 | 776 |
| -2 | 39,529 | 36,283 | 3,246 |
| -1 | 69,464 | 59,997 | 9,467 |
| 0 | 105,732 | 84,620 | 21,112 |
| 1 | 141,554 | 102,973 | 38,581 |
| 2 | 162,654 | 105,244 | 57,410 |
| 3 | 138,642 | 77,153 | 61,489 |
| 4 | 77,351 | 35,598 | 41,753 |
| 5 | 27,537 | 10,202 | 17,335 |
| 6 | 5,985 | 1,778 | 4,207 |
| 7 | 587 | 112 | 475 |

Thus the two rational ranks exhaust the whole Laurent test,
$$
               541649+255917=797566.
$$
This removes the regular six-exterior group. Together with [counts two and ten](mixed-insertion.md), every component of the closed degree-thirteen insertion vanishes on the scalar complex. By the [single variation](mixed-physical.md#the-three-tests) the degree-seven component of the seventh-order physical residual consequently vanishes on the map-rank-four open, including exterior count seven. No change of the lower bulk interactions is needed.

Run `bash mixed-six.sh | cmp - mixed-six.log` for the [rank replay](mixed-six.sh) and [output](mixed-six.log).
