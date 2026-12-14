"""Replay from papers/I_circuits. Requires PyMuPDF, with no figure outputs."""
from pathlib import Path
import hashlib,fitz,json
from urllib.parse import unquote
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
data={}
for name in ('main','supplement'):
 path=Path(name+'.pdf')
 d=fitz.open(path)
 internal=0
 urls=set()
 for i,p in enumerate(d):
  for l in p.get_links():
   if l['kind']==fitz.LINK_URI:
    if 'github.com/lbotao399' in l['uri']:urls.add(unquote(l['uri']))
    continue
   assert l['kind'] in (fitz.LINK_NAMED,fitz.LINK_GOTO) and 0<=l['page']<len(d)
   internal+=1
  pix=p.get_pixmap(matrix=fitz.Matrix(1.6,1.6))
  assert pix.width>900 and pix.height>1300
  assert '??' not in p.get_text() and '\ufffd' not in p.get_text()
  assert all(p.rect.contains(fitz.Rect(*w[:4])) for w in p.get_text('words'))
  assert len(p.get_text('words'))>0

 data[name]=dict(sha256=h(path),pages=len(d),internal_links=internal,github_targets=sorted(urls),words_by_page=[len(p.get_text('words')) for p in d],outside_box=0,unresolved=0)
print(json.dumps(data,indent=2))
