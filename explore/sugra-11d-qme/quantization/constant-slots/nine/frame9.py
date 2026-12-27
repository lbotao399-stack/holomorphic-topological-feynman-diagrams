"""Two-wave frame projection at determinant ten and a linear passive covector."""
from pathlib import Path
import sys,os
sys.argv.append('--marked')
src=Path(__file__).resolve().parents[1]/'ten'/'two_waves.py'
d={"__name__":"frame9"}
code=src.read_text().replace('D = 11','D = 10').replace('floor=10','floor=9')
exec(compile(code,str(src),'exec'),d)
d['H'][(4,True)].append((9,0,-4))
globals().update({x:y for x,y in d.items() if not x.startswith('__')})
