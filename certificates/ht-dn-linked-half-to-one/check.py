import runpy
from pathlib import Path
for step in ('late.py','strip.py'):
    runpy.run_path(str(Path(__file__).with_name(step)),run_name='__main__')
print('PASS adjacent closed source strip [1/2,1], all p>0')
