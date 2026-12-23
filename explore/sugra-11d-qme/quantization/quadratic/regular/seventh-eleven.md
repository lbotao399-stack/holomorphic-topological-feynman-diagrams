# The degree-seven insertion at exterior count eleven

The [frame equation](../../frame-insertion.md#projection-to-a-group-degree) gives $Q\Delta_7 I_6=0$. The [support comparison](../../mixed-seven-input.md) places this input in degree $13$, weight $45$. In the component without a group generator on the [regular rank-three frame](frame.md), the scalar excess is $45-13+7=39$. Hence the parameter $h$ of the [translation quotient](pairs.md) equals $39-4\cdot9+5=8$.

Here $M=(21+n)/4$, so the candidate exterior counts are $3,7,11,15$. In fact the exterior cost bound is $T+n+2M-1=(37+3n)/2$. At $n=19$ the right side is $47$, against $55$ for the seventeen cheapest distinct exterior letters after omitting the translations. Further letters cost at least five each. The pole bound $2p\le T+n+3M$ for $p>1$ gives $2p\le52$ even for the neighboring count sixteen. Forty suffices as a pole cutoff.

At count eleven the ordinary scalar cohomology vanishes in this weight. The [rank calculation](seventh-transfer.md) gives the following lower bounds on the two ranks, using all poles in each interval.

| Signed form count | Middle dimension | Incoming | Outgoing |
|---:|---:|---:|---:|
| $-3$ | 341 | 341 | 0 |
| $-2$ | 5428 | 5393 | 35 |
| $-1$ | 32476 | 31623 | 853 |
| 0 | 127048 | 119720 | 7328 |
| 1 | 379097 | 343346 | 35751 |
| 2 | 919814 | 800013 | 119801 |
| 3 | 1217084 | 1011090 | 205994 |
| 4 | 684927 | 542199 | 142728 |
| 5 | 165963 | 128943 | 37020 |
| 6 | 22628 | 17781 | 4847 |
| 7 | 1569 | 1266 | 303 |
| 8 | 26 | 24 | 2 |
| Total | 3556401 | 3001739 | 554662 |

In the degree-seven frame test the order-seven obstruction is represented by $\{J,\Delta_7 I_6\}$. After eliminating any lower exterior counts, a closed coefficient starting at count eleven can therefore be advanced to count fifteen by subtracting a boundary of the scalar differential $D_\sigma$. Its leading term is the ordinary differential used in the table. This statement leaves the lower counts and the independent scalar part of the order-seven obstruction to be tested separately.

Run `bash seventh-eleven.sh | cmp - seventh-eleven.log` for the [intervals](seventh-eleven.sh) and their [individual rank contributions](seventh-eleven.log). The replay uses the flat version of the transfer with the extra first-index and exterior grades.
