from fractions import Fraction as F
from math import factorial

# Fixed exact L2 norm and alternating bounds on exp(-2 delta).
for delta in [F(1, 8), F(1, 16), F(1, 32)]:
    def tr(n):
        return sum(((-2 * delta) ** j / factorial(j) for j in range(n + 1)), F())
    high = F(15, 512) * (delta/2 + (tr(14) - 1)/4)
    low = F(15, 512) * (delta/2 + (tr(15) - 1)/4) - F(15, 256)*delta**4
    scale=10**15
    lo_grid=low.numerator*scale//low.denominator
    hi_grid=-(-high.numerator*scale//high.denominator)
    assert lo_grid <= low * scale <= high * scale <= hi_grid
    print(f"delta={delta}; [{lo_grid}/{scale},{hi_grid}/{scale}]; width={(hi_grid-lo_grid)}/{scale}")
