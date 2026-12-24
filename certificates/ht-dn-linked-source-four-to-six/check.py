import runpy,sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
for step in ('late.py','strip.py'):
    runpy.run_path(str(root/step),run_name='__main__')
print('PASS source strip [4,6], all p>0')
