#!/usr/bin/env python3
"""Recompute the complete degree-four and weight-nine ordinary simple-pole extension.
Argument: root of a repository checkout pinned at a2a2f09724735498075b8050a9ec0b02d33f87c7.
"""
import os,sys,types
from pathlib import Path
os.environ["SV_WMAX"]="9"
base=Path(sys.argv[1])/"explore/circuit-general"
def load(name,path):
    p=path.read_text()
    if name=="mzv":
        start=p.index("        os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)")
        stop=p.index("    _TABLE[w] = tab",start)
        p=p[:start]+p[stop:]
    if name=="ordinary":
        p=p.replace("n+p+q > 3","n+p+q > 5")
    m=types.ModuleType(name)
    m.__file__=str(path.resolve())
    sys.modules[name]=m
    exec(p,m.__dict__)
    return m
for name in ("mzv","rat","sv","expand"):
    load(name,base/"graphical"/(name+".py"))
ordinary=load("ordinary",base/"three-stars/ordinary.py")
T=[[[0,0,4],[{"z5":"48"},{},{},{}]],[[0,1,3],[{"z5":"12"},{"z5":"-12"},{"z5":"-12"},{}]],[[0,2,2],[{"z5":"8"},{"z5":"-8"},{"z5":"-8"},{"z5":"8"}]],[[0,3,1],[{},{"z5":"-12"},{"z5":"-12"},{"z5":"12"}]],[[0,4,0],[{},{},{},{"z5":"48"}]],[[1,0,3],[{},{},{},{}]],[[1,1,2],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,2,1],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,3,0],[{},{},{},{}]],[[2,0,2],[{"z7":"-126"},{"z7":"-112"},{"z7":"-112"},{"z7":"-224"}]],[[2,1,1],[{"z7":"-112"},{"z7":"-105"},{"z7":"-105"},{"z7":"-112"}]],[[2,2,0],[{"z7":"-224"},{"z7":"-112"},{"z7":"-112"},{"z7":"-126"}]],[[0,0,5],[{},{},{},{}]],[[0,1,4],[{"z3*z3":"48"},{},{},{}]],[[0,2,3],[{"z3*z3":"24"},{"z3*z3":"-24"},{"z3*z3":"-24"},{}]],[[0,3,2],[{},{"z3*z3":"-24"},{"z3*z3":"-24"},{"z3*z3":"24"}]],[[0,4,1],[{},{},{},{"z3*z3":"48"}]],[[0,5,0],[{},{},{},{}]],[[1,0,4],[{},{"z7":"-336"},{"z7":"336"},{}]],[[1,1,3],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,2,2],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,3,1],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,4,0],[{},{"z7":"-336"},{"z7":"336"},{}]],[[2,0,3],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{}]],[[2,1,2],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[2,2,1],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[2,3,0],[{},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[3,0,0],[{},{"z7":"63"},{"z7":"-63"},{}]],[[3,0,1],[{},{},{},{}]],[[3,1,0],[{},{},{},{}]],[[4,0,0],[{"z3*z3*z3":"768","z9":"-2992/3"},{"z3*z3*z3":"384","z9":"-1496/3"},{"z3*z3*z3":"384","z9":"-1496/3"},{"z3*z3*z3":"768","z9":"-2992/3"}]]]
P=((-1,0),(0,-1))
for (n,p,q), row in T:
    for k,(a,b) in enumerate((a,b) for a in P for b in P):
        split=ordinary.ordinary(*a,*b,n,p,q)
        unsplit=ordinary.reference(*a,*b,n,p,q)
        assert split==unsplit
        got={x:str(v) for x,v in ordinary.labels(*a,*b,n,p,q).items()}
        assert got==row[k],((n,p,q),a,b,got,row[k])
print(4*len(T), "ordinary plane residues match pinned single-valued split and unsplit algebra")
