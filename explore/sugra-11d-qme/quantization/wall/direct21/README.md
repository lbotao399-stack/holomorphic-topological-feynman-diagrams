# Three scalar types at twenty-one letters

In the [smaller comparison](../minimal/) the following three ordinary types have isomorphic colour evaluation. Here $M_\lambda$ is the diagonal adjoint quotient of the Schur functor on free Lie words. The last two columns count ordered adjoint trace products and products with one pair of traces joined by the inverse metric, respectively.

| Shape | $M_{(10,4)}$ with possible metrics | $M_{(15,3)}$ with possible metrics | Model | Actual | Ordinary | Joined |
|---|---:|---:|---:|---:|---:|---:|
| $(17,2,2)$ | 3 | 3 | 251 | 251 | 242 | 9 |
| $(16,2,2,1)$ | 50 | 10 | 2256 | 2256 | 2190 | 66 |
| $(16,1,1,1,1,1)$ | 5 | 1 | 395 | 395 | 387 | 8 |

The [character calculation](verify.py) uses the [diagonal action bounds](../action/) and the [additional marked tests](../colour21/). With a metric present the $(10,4)$ action is needed only through nineteen. The three additional eighteen-slot Schur terms vanish even allowing metrics. The $(6,6),(8,4,4),(5,5,5)$ terms also vanish. Neither relation can reach first row sixteen. Indeed adding a letter by Lie substitution increases the first row by at most one. A product of an octic with $(6,6)$ reaches at most fifteen. The remaining ordinary symmetric invariants through degree twenty-one are supplied by products of Chevalley degrees $2,8,12,14,18,20$.

Apply the [ordered trace comparison](../support20/README.md#columns-in-the-image). For the joined terms each trace has between seven and thirteen unmarked letters. At thirteen, two positions in one Young column kill the fully symmetric marked degree-fourteen factor. Every other marked factor has degree two, eight or twelve. Two twelves require twenty-two letters. A marked quadratic just substitutes a Lie word and the two octics are covered at fourteen letters. For the pairing of an octic and a twelfth power, the initial type $(18-j,j)$ is covered through $j=4$ by the same eighteen-letter comparison. At $j=5$ the character with metrics is zero here and $j\ge6$ gives first row at most fifteen. Hence every column is in the model image.

The [fixed columns](columns.txt) and [matrix calculation](rank.cpp) use the [same five active axes, trace contractions and integer bounds](../support20/README.md#evaluation-and-replay). All raw words fit in 63 bits since the largest label is six and the length is at most twenty-one. There are at most nine factors per column. The [ranks](replay.log) modulo $1009$ give all $251+2256+395=2902$ independent copies in characteristic zero. This proves the kernel assertion on these types before jet substitution.

Run **bash replay.sh | cmp - replay.log** with Python 3, NumPy and C++17.
