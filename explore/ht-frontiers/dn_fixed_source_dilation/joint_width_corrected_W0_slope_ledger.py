from fractions import Fraction as F
fin_lo,fin_hi=map(F,('0.02796028366400','0.19723947254476'))
omitted=F('0.00561');terminal=F('0.012701077392')
width=F(175,40064);left=F('-0.0009825')
assert fin_lo-omitted>F('.02235')
upper=fin_hi+omitted+terminal
assert left+upper*width<F('-.00004097')
print('PASS corrected physical W0 curvature bounds and stationary-point exclusion')
