import runpy,sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
arg=sys.argv[1:]
if arg==[]:
    stages=('late.py','strip.py')
elif arg==['late']:
    stages=('late.py',)
elif arg==['middle']:
    stages=('strip.py',)
else:
    raise SystemExit('optional argument: late or middle')
for step in stages:
    runpy.run_path(str(root/step),run_name='__main__')
print('PASS selected stages',stages)
