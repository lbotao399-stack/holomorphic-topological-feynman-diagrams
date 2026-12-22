# Six-order obstruction to strict alternation and a local sign bound

For the fixed signed source in [the convergent logarithmic germ](CONVERGENT_LOG_GERM.md), write \(L_n=[v^n]B(v)\). There are no degrees below two. The exact signs for degrees 2–6 are \(+,-,+,-,-\): the fifth- and sixth-order terms have the same sign. Each floor of \(|L_n|/\pi^2\) is verified by exact squared inequalities.

| degree | sign | floor |
| --- | --- | ---: |
| 2 | + | 502840 |
| 3 | − | 1742006326 |
| 4 | + | 201045613285 |
| 5 | − | 33358188968325 |
| 6 | − | 12723126211208849 |

A separate exact envelope on the circle \(|v|=1/40\) yields \(|B|<3.6\times10^{19}\) and \(40^7\sup|B|<6\times10^{30}\). Combining this with those five Taylor coefficients proves \(B(v)/(\pi^2 v^2)>200000\) for real \(0<|v|\le13\times10^{-6}\). This is a sign for the logarithmic coefficient, not for the full amplitude or for \(v\) of order \(1/33\).

The two protected-source verifiers accept the separately held affine JSON and layer manifest as arguments and the U-layer stream on standard input. Their exact identity and hashes are checked; the raw source is not distributed with this proof. Run `python check-six-log-coefficients.py AFFINE MANIFEST < STREAM` followed by `python check-local-log-sign.py AFFINE MANIFEST < STREAM`. The positivity script trusts the checked low-order floors from the first script. Pure Fraction coefficient and sharp envelope replays passed independently.
