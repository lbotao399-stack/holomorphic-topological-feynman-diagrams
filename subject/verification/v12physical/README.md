# Independent physical checks of the canon

AI review by mixed_review of main 15b8ec4d. The calculations use the physical forms and algebraic inputs in the linked sections. The scripts import no repository code and read no stored answers.

|Claim|Independent derivation|Exact replay|
|---|---|---|
|10.3, 10.6 and 10.8|[Half-line convolution, raw heat facets and the odd ray](wall.md)|[wall.py](wall.py)|
|Ghost-one coefficient in convention U|[Inverse Dolbeault determinant](wall.md#inverse-dolbeault-determinant)|[determinant.py](determinant.py)|
|10.17, four-dimensional Konishi coefficient|[Spoke contraction](wall.md#four-dimensional-spokes)|[konishi.py](konishi.py)|
|10.22–10.25, local D8 cancellation|[Physical theta integral and direct diagonal first jets](d8.md)|[theta.py](theta.py), [cartan.py](cartan.py)|

From this directory with Python 3.10 or later and python-flint 0.9.0, compare standard output with [replay.log](replay.log).

~~~sh
python3 -B wall.py
python3 -B determinant.py
python3 -B konishi.py
python3 -B theta.py
python3 -B cartan.py
~~~

The projected source is essential for mixed signs in 10.3. The wall form sign and the conversion to a physical determinant are separate. The functional derivative in 10.17 needs the inverse colour metric at every spoke. The D8 result is local through order two with the full defining trace pairing and the imported quadratic phase.
