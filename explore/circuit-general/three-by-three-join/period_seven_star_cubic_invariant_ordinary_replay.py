#!/usr/bin/env python3
"""Streaming Data Mine weight-11 descent for the exact seven-star cubic word vector."""
import bz2,hashlib,re,subprocess,sys,json
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from fractions import Fraction as F
from period_seven_star_cubic_invariant_euler_replay import cubic_words
from period_six_star_logged_ordinary_mzv_replay import regularize,flatten,hvector,mzv,polynomial,coefficients

URL='https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt11.prc.bz2'
SIZE=51022344
BLOCK=20_000_000

def raw_blocks():
    paths=[arg for arg in sys.argv[1:] if not arg.startswith('--')]
    if paths:
        with open(paths[0],'rb') as stream:
            while chunk:=stream.read(BLOCK):yield chunk
        return
    def part(start):
        end=min(start+BLOCK,SIZE)-1
        for _ in range(5):
            run=subprocess.run(['curl','-fsSL','--max-time','120','-r',f'{start}-{end}',URL],capture_output=True)
            if run.returncode==0 and len(run.stdout)==end-start+1:return run.stdout
        raise RuntimeError(f'Range {start}…{end}, length {len(run.stdout)}, exit {run.returncode}, stderr {run.stderr!r}')
    nexts=list(range(0,SIZE,BLOCK))
    with ThreadPoolExecutor(max_workers=4) as pool:
        fut={k:pool.submit(part,k) for k in nexts[:4]}
        for i,k in enumerate(nexts):
            yield fut.pop(k).result()
            if i+4<len(nexts):fut[nexts[i+4]]=pool.submit(part,nexts[i+4])

def filtered_table(required):
    code={','.join(map(str,w)).encode():w for w in required}
    out={}; decode=bz2.BZ2Decompressor(); h=hashlib.sha256(); n=0; carry=b''
    symbol=rb'[A-Za-z][A-Za-z0-9_]*(?:\^\d+)?'
    integer=rb'\d+(?:/\d+)?'
    mon=rb'(?:'+integer+rb'(?:\*)?)?'+symbol+rb'(?:\*'+symbol+rb')*|'+integer
    expr=re.compile(rb'(?:[+-]?(?:'+mon+rb'))(?:[+-](?:'+mon+rb'))*')
    row_count=0
    for block in raw_blocks():
        n+=len(block);h.update(block)
        data=carry+decode.decompress(block)
        pending=data.rfind(b';')+1
        for m in re.finditer(rb'Fill alt11\(([^)]*)\)\s*=([^;]*);',data[:pending]):
            row_count+=1
            if m[1] in code:
                v=m[2].translate(None,b' \n\t\r'+bytes((92,)))
                assert expr.fullmatch(v),(m[1],v[:200])
                out[code[m[1]]]=None if v==b'0' else v
        carry=data[pending:]
        print('streamed',n,'matching',len(out),'of',len(required),'rows',row_count,flush=True)
    assert n==SIZE and decode.eof and row_count==78732
    assert len(out)==len(required),set(required)-set(out)
    assert h.hexdigest()=='7a03980678d6026126b5a7c3030a4078379dbec56c09d960c9f29921fe31e816'
    print('Authenticated replay hash:',h.hexdigest(),flush=True)
    manifest=json.dumps([[list(w),hashlib.sha256(v or b'0').hexdigest()] for w,v in sorted(out.items())],separators=(',',':'))
    print('Selected row manifest SHA-256:',hashlib.sha256(manifest.encode()).hexdigest(),flush=True)
    assert hashlib.sha256(manifest.encode()).hexdigest()=='896a72f0e3d0431570232bb0bd7ae5c16d930242dbf439e9e340c6134752c67c'
    if '--manifest' in sys.argv:print(manifest,flush=True)
    return out

def hoffman(w):
    if w==0:yield ()
    for a in (2,3):
        if w>=a:
            for tail in hoffman(w-a):yield (a,)+tail

def main():
    R=cubic_words()
    T=flatten(R)
    names=list(hoffman(11))
    basis=[mzv(*ns) for ns in names]
    checks=[polynomial(mzv(4),mzv(7)),polynomial(mzv(3,1),mzv(7))]
    required=set()
    for W in [T]+basis+checks:
        H=Counter()
        for w,c in W.items():
            for s,f in regularize(w).items():H[s]+=c*f
        required.update(w for w,c in H.items() if c)
    print('Level-two word product count and finite table requirement:',len(R),len(required),flush=True)
    tab=filtered_table(required)
    control=coefficients([hvector(checks[0],tab)],hvector(checks[1],tab))
    assert control==[F(1,4)]
    target=hvector(T,tab)
    coords=coefficients([hvector(W,tab) for W in basis],target)
    expected='40948272479010816/3130084475 -65097679543492608/3130084475 -478543224246386688/15650422375 -13345521425620992/3130084475 10621891584/6125 313286252606521344/15650422375 10495236096/6125 10492084224/6125 10137747456/6125'.split()
    assert coords==list(map(F,expected))
    print('Ordinary weight-eleven coordinates:',list(zip(names,map(str,coords))),flush=True)
if __name__=='__main__':
    main()
