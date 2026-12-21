"""Add only newly generated raw-aligned low tensors, matching both heldouts."""
import hashlib,json,sys
from pathlib import Path
d=Path(sys.argv[2])
pins=json.loads(Path(sys.argv[1]).read_text())
pre=json.loads((d/'raw_preflight.json').read_text())
for p in (1000003,1000033):
 x=json.loads((d/f'off_grid_{p}.json').read_text())
 assert x['kind']=='r4-off-grid-passed' and x['p']==p and x['widths']==['11','4','13','6']
 assert x['rawManifestSHA']==pre['rawManifestSHA'] and x['channels']==[0,1,2]
for k in range(3):
 f=f'newtonR4C{k}.json'
 b=(d/f).read_bytes()
 h=hashlib.sha256(b).hexdigest()
 z=json.loads(b)
 for p in (1000003,1000033):
  assert json.loads((d/f'off_grid_{p}.json').read_text())['tensors'][k]==h
 tags=dict(kind='r4-pure-integrated-source',k=f'R4C{k}',degree=16,scale=str(64*4**(7-k)),rawManifestSHA=pre['rawManifestSHA'])
 assert all(z.get(j)==v for j,v in tags.items())
 pins['grid/'+f]=dict(sha256=h,tags=tags)
print(json.dumps(pins,indent=2,sort_keys=True))
