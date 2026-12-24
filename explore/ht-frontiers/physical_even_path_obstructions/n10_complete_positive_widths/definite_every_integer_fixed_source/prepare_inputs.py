#!/usr/bin/env python3
"""Build or reuse pinned parent n10 inputs. No network access."""
import hashlib,json,os,sys,subprocess,shutil,importlib.util
from pathlib import Path
here=Path(__file__).resolve().parent
work=here/'work';work.mkdir(exist_ok=True)
parent=Path(os.environ.get('N10_PARENT',str(here.parent))).expanduser().resolve()
node=os.environ.get('NODE','node')
py=sys.executable
mode=sys.argv[1] if len(sys.argv)>1 else 'prepare'
assert mode in ('prepare','nodes-regenerate')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(path,want):
    if not path.is_file() or sha(path)!=want:
        raise SystemExit(f"Missing or incorrect SHA256: {path} (expected {want}).")
def local_or_copy(local, key, digest):
    if key in os.environ:
        src=Path(os.environ[key]).expanduser().resolve()
        check(src,digest)
        if src!=local:shutil.copyfile(src,local)
    if local.exists():
        check(local,digest)
        return True
    return False
B='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0'
S='f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb'
R='b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb'
if mode=='prepare':
    dst=work/'baseline_compact_controls.json'
    if not local_or_copy(dst,'BASELINE_COMPACT',B):
        s=parent/'signed_grid.cjs'
        if (parent/'compact_controls.json').is_file():
            check(parent/'compact_controls.json',B);shutil.copyfile(parent/'compact_controls.json',dst);args=[]
        elif 'BASELINE_GRID' in os.environ:
            args=['grid',str(Path(os.environ['BASELINE_GRID']).expanduser().resolve())]
        elif (parent/'signed_B_grid.json').is_file():
            args=['grid',str(parent/'signed_B_grid.json')]
        else:
            args=['full']
        if args:
            if not s.is_file():raise SystemExit('Parent signed_grid.cjs missing; set N10_PARENT or BASELINE_COMPACT.')
            subprocess.run([node,str(s),*args,'--emit',str(dst)],check=True,cwd=parent)
        check(dst,B)
dst=work/'nodes.json'
if mode=='nodes-regenerate' or not local_or_copy(dst,'REFINED_NODES',R):
    seed=work/'seed_nodes.json'
    gen=parent/'jacobi_nodes.py'
    if not local_or_copy(seed,'SEED_NODES',S):
        if not gen.is_file():raise SystemExit('Parent jacobi_nodes.py missing; set N10_PARENT, SEED_NODES, or REFINED_NODES.')
        subprocess.run([py,str(gen),'--output',str(seed)],check=True,cwd=parent)
    check(seed,S)
    if not gen.is_file():raise SystemExit('Parent jacobi_nodes.py missing; set N10_PARENT or provide REFINED_NODES.')
    spec=importlib.util.spec_from_file_location('parent_jacobi_nodes',gen)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    mod.DS=[mod.N**j for j in range(111)]
    G=json.loads(seed.read_bytes())
    for n in (95,110):G[str(n)]=mod.gauss(n)
    dst.write_text(json.dumps(G,separators=(',',':')))
check(dst,R)
dst.with_suffix('.json.sha256').write_text(R+'\n')
print('All requested baseline/node inputs match pinned SHA256.')
