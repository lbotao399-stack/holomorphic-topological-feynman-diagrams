from fractions import Fraction as F
from collections import OrderedDict
rows=OrderedDict()
def put(key,lo,hi):rows[key]=F(lo)/10**6,F(hi)/10**6  # inputs in micro-units
put('all exterior','27.871989','38.736080')
put('middle min>=8 annulus','9.6401536','49.5057494')
put('same-focus origin 1/8','-0.073672956','0.071215881')
put('same-focus marker 1/8','-6.7433765','6.2221046')
put('opposite focus 0p 1/8','-1.7137177','1.7218100')
put('opposite focus p0 1/8','-73.022263','73.098251')
put('all separated focal strips','-29.672104','157.097472')
put('ordinary full-sphere band A both orders','49.095271','52.604014')
put('ordinary full-sphere band B u','48.539743','55.410922')
put('ordinary full-sphere band B v','20.130481','21.185705')
optional={'restricted separated box':(F('3.3066713')/10**6,F('4.7733289')/10**6)}
def sums(tab):return tuple(sum((r[i] for r in tab.values()),F(0)) for i in (0,1))
for name,T in [('covered without restricted asymmetric box',rows),('covered with restricted asymmetric box',rows|optional)]:
 lo,hi=sums(T)
 print(name,format(float(lo),'.15g'),format(float(hi),'.15g'))
 assert lo>0
