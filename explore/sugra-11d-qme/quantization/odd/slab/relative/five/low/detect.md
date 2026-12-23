# Five wave evaluations for the degree-five class

Use the [one-pairing quotient](README.md) $F_1/F_2$ with eight strict vectors and a closed relative-degree-five symbol. Subtract an incoming boundary to set the $3781$ normalizing wave evaluations below to zero. **The resulting five evaluations on rows $4042,4043,4044,4045,4046$ detect the entire class.** Each uses five second-order vectors, two third-order vectors and a fifth-order vector. The fifth-order vector has the only nonzero pairing with $k$.

In particular the cohomology of the full [degree-five symbol](../) injects into these five numbers. They need not be independent over the rationals. This preliminary test uses only the one-pairing quotient. The [joint rank](README.md#coupling-the-first-two-counts) subsequently forces all five normalized values to vanish on cycles lifting to the full symbol.

## Normalizing the input

Denote the bracket by $b$ as in the [relative complex](../../). Keep distinguished excess $a\ge4$, thus derivative order at least five. Lower distinguished excesses form a subcomplex because the bracket can only decrease the distinguished excess. Write $P$ for the projection to the retained quotient. By the [character table](../high/d5) its degree-seven dimension is
$$
                         4552+959+108+5=5624 .
$$
At degree eight its four profiles give the table below. Digits list excesses, ordinary ones first and distinguished last.

| Profile | Dimension | Wave rows, starting at zero |
|---|---:|---|
| 1111111 / 6 | 49 | 0–64 |
| 1111112 / 5 | 782 | 65–862 |
| 1111113 / 4 | 1168 | 863–2046 |
| 1111122 / 4 | 4607 | 2047–6669 |

Use the [generator](coupled.hpp) at $k=e^5$ and $u,v$ the two potential polarizations. For reproducibility the [test](detect.hpp) reseeds the 32-bit Mersenne Twister with $6805$ just before the first row, using successive calls to `sample` with flag $-1$. Take the components modulo $17$ in $0,\ldots,16$. Lift these integers to the rationals, replacing the component of each vector polarization at the first nonzero one of the first four momentum entries by the unique rational number enforcing transversality. This preserves its pairing with $k$ and reduces to the original wave. Take the coefficient of the indicated derivative orders, with the same alternation as in the [bracket test](README.md).

The normalizing rows are the following inclusive intervals.
$$
\begin{gathered}
 0\text{–}48,\quad65\text{–}298,\quad300\text{–}353,\quad
 480\text{–}540,\quad640\text{–}648,\quad650\text{–}668,\\
 670\text{–}734,\quad736\text{–}1447,\quad
 1449\text{–}2031,\quad2047\text{–}4041 .
\end{gathered}
$$
Write $N$ for evaluation on these rows and $L$ for evaluation on the five remaining rows $4042$ through $4046$. Both factor through $P$.

The incoming ranks in this quotient at seven and eight slots are at least $1843$ and $3781$. They sum to $5624$, so they are exact. In particular $\operatorname{rank}(P b)=3781$ from seven to eight. Already $N b$ has rank $3781$. For any cycle $f$ choose a primitive candidate $z$ by solving
$$
                       N b z=N f .
$$
One can use the pivot columns of the incoming matrix and their rational lifts. Every choice gives the same $P b z$. The five tests are $L(f-bz)$. They are unchanged by altering $f$ by a boundary. No complementary values of $f$ are required.

## Why the five numbers suffice

At eight slots on the full one-pairing quotient the [ranks](verify.log) are at least $60342$ incoming and $129196$ outgoing, on dimension $189543$. Stack the outgoing test with $N,L$. The stacked matrix has rank at least
$$
                    129196+3786=132982 .                          \tag{1}
$$
Here is the rank argument including its characteristic-zero interpretation.

Use the actual columns and outgoing rows from the six stages at one pairing. The $64$ final retained combinations vanish on every one of those rows modulo $17$ by [kernel propagation](README.md#finite-field-verification). In this schedule no earlier history is discarded. Append the incoming boundaries from the restricted seven-slot test, lifting each source to the full one-pairing space. They too vanish on the outgoing rows, by $b^2=0$. Their restriction really is the matrix used in the preceding calculation, since discarded lower excesses cannot enter the four profiles. Evaluation on $N,L$ gives rank $3786$ on the appended boundaries and the $64$ combinations together, and rank $3781$ already on $N$ for the appended boundaries. The [replay](detect.hpp) selects the indicated rows by two independent-row extractions.

Thus the uncompressed stack on the original trial columns and the appended boundaries has a nonzero minor of order (1) modulo $17$. Only these trial columns, waves and boundaries have to lift. The $64$ kernel combinations themselves need not lift to cycles. The minor proves (1) in characteristic zero.

It follows that the joint kernel of the bracket and $N,L$ has dimension at most
$$
                       189543-132982=56561 .
$$
But the subspace of boundaries with zero $P$ has dimension at least
$$
                         60342-3781=56561
$$
and lies in that kernel. They are therefore equal. This proves the assertion for the one-pairing quotient. The [higher pairing calculation](../) gives $H^8(F_2)=0$, so it proves the assertion on the full symbol as well.

## Returning to the coefficient

Choose a linear section on the image of the five tests on full degree-five cycles, taking values in cycles normalized by $N$. It exists by lifting the incoming changes and solving the finite homogeneous closure equations with those five values prescribed. Fix pivots once. Subtract the section evaluated on the actual coefficient. The difference has a primitive by the preceding argument and the successive higher-pairing lifts. Subtract the full boundary of this primitive via the [power-seven generator](../../#ranks). This gives an actual representative whose degree-five part depends only on the five numbers, keeping the lower relative degrees, the induced four-form-count term and the power-fourteen primitive. Its change at power fourteen starts at three field strengths. On a full cycle the joint rank makes the section zero.

Run the two one-pairing replays in this directory.

~~~sh
python3 -IB replay.py --pair 7 1
python3 -IB replay.py --pair 8 1
~~~
