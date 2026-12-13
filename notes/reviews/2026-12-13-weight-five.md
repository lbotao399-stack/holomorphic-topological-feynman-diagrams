# Additional arithmetic on the weight-five support calculation

I adapted the [eleven-root character integral](2026-12-13-origin-support.md)
to the unquotiented ten-coordinate space of the
[second-order curvature proof](../../explore/sugra-11d-qme/curvature-coupling/second-order/README.md).
The dual coefficient now uses the entire symmetric power of the
skew module. The translation slots use an exterior power of the
dual standard representation. With $x$ nonlinear vector inputs,
coefficient index $b$ and scalar index shift $h$, the magnitude
of a negative Laurent exponent is bounded by $1+x+b+h+4$.
The first one comes from distinct translation labels and the
last four from the Weyl factor. This bound is at most ten on
each of the 28 profiles. Thus the same 42 integral ring
evaluations compute all multiplicities exactly. Eight survive
with multiplicity one, in agreement with the original count.

Here are four alternate evaluations of the support arrows in
the notation and orientation after removing the common
translation factor in the linked proof.

* Use $C=E_{25}$ and $F=L_{25}$ on the first four translations.
  The transport coefficient is $-1$.
* For $C=E_{24}+E_{35}$ and $F=L_{24}+L_{34}+L_{51}$ the degree
  minus five arrow gives $1$.
* For $C=E_{15}$ and $F=L_{12}+L_{43}$ with $Y^4_{55}=1$ the
  next arrow gives $-2$.
* Use the directed cycle $1,3,2,4,5,1$ for the five $L$ entries.
  Both orders in each of the two unpaired skew slots contribute
  equally to the final arrow, giving $60$.

The [script](2026-12-13-weight-five.py) uses the wedge of the
specified closed linear forms to evaluate the quadratic-field
replacement. [Receipt](2026-12-13-weight-five.json)

~~~sh
python -B 2026-12-13-weight-five.py | cmp - 2026-12-13-weight-five.json
~~~
