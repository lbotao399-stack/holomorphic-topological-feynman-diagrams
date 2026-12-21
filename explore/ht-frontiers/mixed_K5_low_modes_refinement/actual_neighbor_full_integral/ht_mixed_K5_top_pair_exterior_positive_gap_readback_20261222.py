from fractions import Fraction as F
from pathlib import Path
import json,sys
r=json.loads(Path(sys.argv[1]).read_text().splitlines()[0])
assert (r['B0'],r['J0'],r['NM'],r['siteCells'])==(24,10,1,[57600]*3)
pi=F('3.141592653589793')
rt=F('1.772453850905515')
assert rt**2<pi
d=F('.55700627637485')
assert 256*pi*rt*F(r['modes'][0])>d
b=F('.565838237718020')
a=F('1.324806965306444191')
assert 4*(b+d)>F(22,7)*a
print('strict original canonical < exterior')
