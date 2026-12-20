#!/usr/bin/env python3
"""Streaming Data Mine weight-12 descent for the exact even-six word vector."""
import bz2,hashlib,re,subprocess,sys,json
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from fractions import Fraction as F
from period_even_dilog_bare_euler_word_replay import exact_bare_words
from period_six_star_logged_ordinary_mzv_replay import regularize,flatten,hvector,mzv,polynomial,coefficients

URL='https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt12.prc.bz2'
SIZE=341222257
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
        for m in re.finditer(rb'Fill alt12\(([^)]*)\)\s*=([^;]*);',data[:pending]):
            row_count+=1
            if m[1] in code:
                v=m[2].translate(None,b' \n\t\r'+bytes((92,)))
                assert expr.fullmatch(v),(m[1],v[:200])
                out[code[m[1]]]=None if v==b'0' else v
        carry=data[pending:]
        print('streamed',n,'matching',len(out),'of',len(required),'rows',row_count,flush=True)
    assert n==SIZE and decode.eof and row_count==236196
    assert len(out)==len(required),set(required)-set(out)
    assert h.hexdigest()=='cb77fa319289a10b5a0ffcebf19df501231c468fdd1bdabdf1f2cb875252db34'
    print('Authenticated replay hash:',h.hexdigest(),flush=True)
    manifest=json.dumps([[list(w),hashlib.sha256(v or b'0').hexdigest()] for w,v in sorted(out.items())],separators=(',',':'))
    print('Selected row manifest SHA-256:',hashlib.sha256(manifest.encode()).hexdigest(),flush=True)
    assert hashlib.sha256(manifest.encode()).hexdigest()=='614c968dcd3ea91ffac94e6d7e7a1280f17cbe7294967d0300becdca61190205'
    if '--manifest' in sys.argv:print(manifest,flush=True)
    return out

def hoffman(w):
    if w==0:yield ()
    for a in (2,3):
        if w>=a:
            for tail in hoffman(w-a):yield (a,)+tail

def main():
    R=exact_bare_words(6)
    T=flatten(R)
    names=list(hoffman(12))
    basis=[mzv(*ns) for ns in names]
    checks=[mzv(12),polynomial(mzv(2),mzv(10))]
    required=set()
    for W in [T]+basis+checks:
        H=Counter()
        for w,c in W.items():
            for s,f in regularize(w).items():H[s]+=c*f
        required.update(w for w,c in H.items() if c)
    print('Level-two word product count and finite table requirement:',len(R),len(required),flush=True)
    tab=filtered_table(required)
    control=coefficients([hvector(checks[0],tab)],hvector(checks[1],tab))
    assert control==[F(2275,1382)] # zeta(2)*zeta(10)/zeta(12) from the even Bernoulli formulas
    target=hvector(T,tab)
    coords=coefficients([hvector(W,tab) for W in basis],target)
    expected='297331103442275238150144/1287665594233025 -5774425941181612032/1051155587129 -156033553916051693568/7358089109903 -4712711254341967872/325579164155 -669678372963491033088/36790445549515 -862246286539104946176/36790445549515 -87761989865490573312/7358089109903 -24265953408627002880/7358089109903 -99861017151176598528/7358089109903 -428390730106376666112/36790445549515 -14389723838937655296/7358089109903 0'.split()
    assert coords==list(map(F,expected))
    print('Ordinary weight-twelve coordinates:',list(zip(names,map(str,coords))),flush=True)
if __name__=='__main__':
    main()
