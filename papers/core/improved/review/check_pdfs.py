import fitz,sys,re,collections
from pathlib import Path as P
from urllib.parse import unquote
repo=P(sys.argv[1])
master=fitz.open('main.pdf')
names=master.resolve_names()
bad=[];seen=set()
for pdf in sorted(P('deliverables').glob('**/*.pdf')):
 d=fitz.open(pdf)
 pua=0;links=0;external=0
 for p in d:
  pua+=sum(0xe000<=ord(c)<=0xf8ff for c in p.get_text())
  for l in p.get_links():
   links+=1
   if l['kind']==4:
    if not 0<=l.get('page',-1)<len(d):bad.append((pdf,p.number+1,l))
   if l['kind']==3:
    external+=1
    path,_,dest=l['file'].partition('#nameddest=')
    if not (pdf.parent/path).is_file() or dest not in names:bad.append((pdf,p.number+1,l))
   url=l.get('uri','')
   if 'github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/' in url:
    f=unquote(url.split('/main/')[-1].split('#')[0]);seen.add(f)
    if not (repo/f).exists():bad.append((pdf,p.number+1,f))
 print(pdf,len(d),links,external,pua)
 if pua:bad.append((pdf,'PUA',pua))
print(len(seen),'distinct repository references,',len(bad),'bad',str(bad[:4])[:540])
assert not bad
