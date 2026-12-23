# Relative degree three

In the [quadratic term](../) take the leading relative symbol at degree three in $k=(p_+-p_-)/2$. Its potential covectors $u,v$ alternate. The total excess of the strict vector orders over one is fifteen. For $h$ vector slots and $r$ nonzero pairings $k(v_i)$ use the [primary filtration](../pairings.md) with $a=3$, $\mu=(1,1)$.

The [primary character](primary.py) uses the [degree-five calculation](../five/#dimensions-on-the-filtration) with $5-r$ replaced by $3-r$, hence distinguished momentum degree $1+r$ in the four-variable calculation. Subtract the three quotient dimensions from the [full five-variable character](../dimensions.py) separately at each profile of vector orders. The [results](primary.log) are

| Subquotient | $h=7$ | $h=8$ | $h=9$ |
|---|---:|---:|---:|
| $F_0/F_1$ | 154111 | 689605 | 1696205 |
| $F_1/F_2$ | 259901 | 1606232 | 5211618 |
| $F_2/F_3$ | 99718 | 862378 | 3743475 |
| $F_3$ | 1346 | 26537 | 221911 |
| Total | 515076 | 3184752 | 10873209 |

The [five- and six-slot projections](tail/) give
$$
                  26537=1326+21075+4136.
$$
Thus the cohomology of $F_3$ at eight slots is zero. For any closed degree-three symbol take a rational section of the image of the projection from cycles to $F_0/F_3$, fixing pivots once. The difference from that section is a closed symbol in $F_3$ and is the bracket of a seven-slot symbol there. Lift the latter by [formula (1)](../four/lift.md) with $d=3$ and add the lift to the [power-seven generator](../#ranks). This prescription retains the forced terms in $F_3$, including both lower relative degrees from transport, the change to $A''_4$ and both terms in $Y''$. Apply this to the physical coefficient after the [degree-five reduction](../five/#one-pairing-and-the-full-primitive) and the [degree-four primitive](../four/#the-coupled-bracket).

Run `python3 -IB primary.py | cmp - primary.log` and `python3 -IB tail/replay.py`.

## Coupled tests at two pairings

The [ordered tests](branch/) separate the horizontal and two potential directions. On $F_2/F_3$ the individual incoming and outgoing ranks leave at most eight classes. A projection onto one active potential direction of excess at least five gives the [joint constraint](branch/#two-primary-pairings)
$$
             862378-95035-767335-(3534-3526)=0 .
$$
The exact sequence with $F_3$ therefore gives $H^8(F_2)=0$.

For the actual closed symbol choose a rational section on its projection modulo $F_2$ as above. The difference from its chosen lift is closed in $F_2$. First solve its seven-slot primitive modulo $F_3$, lift and subtract the whole bracket. Apply the preceding $F_3$ primitive to the remainder. Lift both terms to the two potential momenta by the [transport formula](../four/lift.md) and add them to the same [power-seven generator](../#ranks). Thus no independent class supported at two or more pairings remains. This preserves the one-field-strength primitive, the terms forced by the projection and the induced changes at power fourteen.

The [tests at zero and one pairing](low/) give incoming ranks at least $138351$ and $241821$, respectively. At zero pairings the mixed test for sectors $011$ and $021$ adds twenty outgoing conditions. The [alternating two-mark test](low/#combining-the-two-extensions) adds a further $85$ conditions, giving
$$
            \dim H^8(F_0/F_1)\le689605-138351-551221=33 .
$$
The [ordered sectors](branch/) $000,010,020$ detect every class in this quotient. Both lower primary quotients remain open.

Run `python3 -IB branch/replay.py` and `python3 -IB low/replay.py`. Both accept `--check` for their shorter tests.
