"""The moving meson primitive by trace-dual matrix-unit sewings."""
from itertools import combinations, product
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys
import json

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent.parent/'threshold'))
import brane
from boundary import add
import reconstruct
from primitive import S, bx, q1
from holography.bg_complex import BG1, M, T, P, MM, R, mtype

alg=S.ALG
bg=BG1(alg)
labels=(None, (1,2), (1,4), (3,2), (3,4))
def polyop(f,kind):
    out={}
    for mono,c in f.items():
        if kind=='q':row=bg.Q(list(mono))
        elif kind=='d':row=bg.Delta(list(mono),2)
        elif kind=='r':row=bg.Dr(mono)
        else:row=fan(mono)
        add(out,row,c)
    return out

def eps(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])

def pack(mono):
    letters, ends, links = {}, {}, {}
    for t,word in mono:
        off=len(links)
        stream=[]
        if t:
            stream.append(off)
            ends[off]=labels[t][0]
        for x in word:
            i=off+len(stream)
            stream.append(i)
            letters[i]=x
        if t:
            ends[off+len(stream)]=labels[t][1]
            stream.append(off+len(stream))
        links.update(zip(stream,stream[1:]+([None] if t else [stream[0]])))
    return letters,ends,links

def reconnect(links,ends,i,j,color):
    # Negative symbols -1,-2 denote the outputs, -3,-4 the dual spokes.
    paired={i:-3,j:-4,-3:i,-4:j}
    new=dict(links)
    new.update(zip(color,color[1:]+color[:1]))
    def follow(t):
        return new[paired[t]]
    closed=set(paired)
    lines={}
    for t,y in new.items():
        if t not in paired:
            while y in paired:
                closed.remove(y)
                y=follow(y)
            lines[t]=y
    loops=0
    while closed:
        t=closed.pop()
        y=follow(t)
        while y!=t:
            closed.remove(y)
            y=follow(y)
        loops+=1
    paths=[]
    while lines:
        start=next((i for i in lines if ends.get(i) in (1,3)),min(lines))
        path=[start]
        t=lines.pop(start)
        while t is not None and t!=start:
            path.append(t)
            t=lines.pop(t)
        paths.append(path)
    return 2**loops,paths

def fan(mono):
    letters,ends,links=pack(mono)
    out={}
    alltheta=(1,2,3)
    for i,j in combinations(letters,2):
        theta=[]
        sign=1
        pref=0
        old=[]
        for t in links:
            if t in (i,j):
                ss=S.KEYS[letters[t]][2]
                comp=[v for v in alltheta if v not in ss]
                theta+=comp
                sign*=S.sigma(ss)*(-1)**(pref*len(comp))
            elif (t in ends and ends[t]<3) or (t in letters and alg.par[letters[t]]):
                pref+=1
                old.append(t)
        if len(set(theta))!=len(theta):continue
        rest=[v for v in alltheta if v not in theta]
        for c,d in [(-3,-4),(-4,-3)]:
            for coeff,color in ((1,[d,c,-1,-2]),(-1,[d,-1,c,-2]),
                                (-1,[c,-1,d,-2]),(1,[-1,c,d,-2])):
                loops,paths=reconnect(links,ends,i,j,color)
                for mask in product((0,1),repeat=len(rest)):
                    s1,s2=([v for v,m in zip(rest,mask) if m==end] for end in (0,1))
                    wt=F(loops*coeff*sign*eps(s1+s2+theta)*(-1)**(
                        (1+len(s1))*(3-len(s1))+(1+len(s2))*len(theta)),2)
                    for x,y in [(1,0),(0,1)]:
                        value=wt*(x-y)
                        fresh={**letters,-1:S.L(x,y,s1),-2:S.L(y,x,s2)}
                        odd=[t for t in (-1,-2) if alg.par[fresh[t]]]+old
                        rearranged=[odd.index(t) for path in paths for t in path if t in odd]
                        value*=eps(rearranged)
                        gens=[]
                        for path in paths:
                            if path[0] in ends:
                                t=mtype(ends[path[0]]==1,ends[path[-1]]==2)
                                w=tuple(fresh[k] for k in path[1:-1])
                                if t!=M and not w:value=0
                            else:
                                t=T
                                s,w=alg.canon_cyclic(tuple(fresh[k] for k in path))
                                value*=s
                            gens.append((t,w))
                        s,key=bg.canon(gens)
                        if s and value:add(out,{key:s*value})
    return out


def triangle(a,b):
    result={}
    assert all(len(m)==1 for m in a) and all(len(m)==1 for m in b)
    for mono1, mono2 in product(a,b):
        mono=mono1+mono2
        letters,ends,links=pack(mono)
        assert not ends
        for i,j in product((0,1),(2,3)):
            other=1-i
            theta=[]
            sign=1
            pref=0
            old=[]
            for t in links:
                if t in (i,j):
                    ss=S.KEYS[letters[t]][2]
                    comp=[v for v in (1,2,3) if v not in ss]
                    theta+=comp
                    sign*=S.sigma(ss)*(-1)**(pref*len(comp))
                elif alg.par[letters[t]]:
                    pref+=1
                    old.append(t)
            if len(set(theta))!=len(theta):continue
            rest=[v for v in (1,2,3) if v not in theta]
            sign*=eps(rest+theta)*(-1)**((1+len(rest))*len(theta))
            for coeff,color in ((1,[-3,-4,-1]),(-1,[-4,-3,-1])):
                loops,paths=reconnect(links,ends,i,j,color)
                assert loops==1 and len(paths)==1
                path=paths[0]
                for x,y in [(1,0),(0,1)]:
                    value=-a[mono1]*b[mono2]*sign*coeff*(x-y)
                    fresh={**letters,-1:S.L(x,y,rest),other:S.L(y,x,S.KEYS[letters[other]][2])}
                    odd=([-1] if alg.par[fresh[-1]] else [])+old
                    value*=eps([odd.index(t) for t in path if t in odd])
                    s,w=alg.canon_cyclic(tuple(fresh[k] for k in path))
                    if s and value:add(result,{((T,w),):s*value})
    return result

def trace(word,coef=1):
    s,w=alg.canon_cyclic(tuple(word))
    return {((T,w),):s*coef} if s else {}

def pair(i,j):
    return trace((S.BETA[i],S.GAMMA[j]),S.BETA_SIGN[i])

def trace_correction():
    g13=pair(0,2)
    g12=pair(0,1)
    g23=pair(1,2)
    d=pair(0,0)
    add(d,pair(1,1),-1)
    out={}
    add(out,triangle(g13,d),-2)
    add(out,triangle(g12,g23),-2)
    T1=trace((S.L(1,0,(3,)),S.L(0,1,(2,3))),2)
    add(T1,trace((S.L(0,1,(3,)),S.L(1,0,(2,3)))),-2)
    assert len(out)==14 and out==polyop(T1,"q")
    return out,T1
def reconstruct_terms(q):
    # Run in this script process only. Reuse the original block solver with
    # the larger Taylor alphabet and restore its original algebra afterwards.
    old=reconstruct.ALG,reconstruct.BG
    reconstruct.ALG,reconstruct.BG=alg,bg
    try:
        output={}
        corrected={}
        for n in (1,2):
            residual=polyop(corrected,'q')
            add(residual,q[n])
            blocks=defaultdict(dict)
            for mono,v in residual.items():
                key=tuple(sorted(i for t,w in mono for i in w))
                blocks[key][mono]=-v
            corrected,relations={},{}
            for key,block in sorted(blocks.items()):
                v,w=reconstruct.solve_block(key,n+1,block)
                add(corrected,v)
                add(relations,w)
            output['K'+str(n+1)]=corrected
            output['rho'+str(n)]=relations
        return output
    finally:
        reconstruct.ALG,reconstruct.BG=old

def encode(poly):
    return [' '.join([str(c)]+[str(t)+'['+','.join(str(i) for i in w)+']' for t,w in m])
            for m,c in sorted(poly.items())]

def decode(rows):
    result={}
    for row in rows:
        coeff,*words=row.split()
        mono=[]
        for word in words:
            t,w=word[:-1].split('[')
            mono.append((int(t),tuple(int(x) for x in w.split(',') if x)))
        sg,m=bg.canon(tuple(mono))
        assert sg==1 and tuple(mono)==m and m not in result
        result[m]=F(coeff)
    return result

def multiply_vacuum(f):
    result={}
    for word,c in f.items():
        sign,m=bg.canon(list(word)+[(M,()),(M,())])
        if sign:add(result,{m:c*sign})
    return result

def contractions(poly):
    for mono in poly:
        assert sum(bg.ber(g) for g in mono)==2
        assert not any(bg.is_zero_mode_b(g) for g in mono)
        assert sum(bg.gh(g) for g in mono)==-1
        assert tuple(map(sum,zip(*(alg.wword(w) for _,w in mono))))==(0,1,2,1,1)

def matrix_entries(pol):
    """Specialize a free trace expression to traceless two-by-two matrices."""
    out={}
    for mono,c in pol.items():
        assert all(t==T for t,w in mono)
        bx.add(out,bx.product(tuple(w for t,w in mono)),c)
    return out


def product_checks():
    import primitive
    checked=0
    for i,j,k,r in product(range(3),repeat=4):
        if i==j or k==r:
            continue
        a,b=pair(i,j),pair(k,r)
        val=triangle(a,b)
        assert matrix_entries(val)==primitive.scaled(
            primitive.triangle(matrix_entries(a),matrix_entries(b)),-1)
        prod={}
        for w1,x in a.items():
            for w2,y in b.items():
                sign,w=bg.canon(w1+w2)
                if sign:
                    add(prod,{w:x*y*sign})
        f=polyop(prod,'fan')
        assert matrix_entries(f)==q1(matrix_entries(prod))
        add(f,polyop(val,'q'))
        assert not f
        checked+=1
    assert checked==36


def quadratic_checks():
    from boundary import invariant_generators
    pivots={}
    closed=[]
    active=0
    for word in invariant_generators(2):
        lift=trace(word)
        col=polyop(lift,"q")
        fan_value=polyop(lift,"fan")
        assert matrix_entries(fan_value)==q1(matrix_entries(lift))
        active+=bool(fan_value)
        while col:
            row=min(col)
            if row not in pivots:
                pivots[row]=(col,lift)
                break
            pivot,pre=pivots[row]
            a=F(-col[row],pivot[row])
            add(col,pivot,a)
            add(lift,pre,a)
        if not col:
            assert not polyop(lift,'q')
            assert not polyop(lift,'fan')
            closed.append(encode(lift))
    assert len(closed)==17
    return dict(nonzero_individual_fans=active,cycles=closed)


def run(write=False):
    import primitive
    product_checks()
    target,T1=trace_correction()
    parts=brane.load_primitive()
    # All original labels occur unchanged at level >= 6.
    assert all(alg.w[i]==brane.ALG.w[i] for i in range(brane.ALG.n))
    prim=[reconstruct.unflavoured(parts[f'C{i}']) for i in range(4)]
    tree=reconstruct.unflavoured(brane.prefactors(0)[1])
    rho=reconstruct.unflavoured(parts['rho2'])
    for i in range(4):
        row=polyop(prim[i],'q')
        if i<3:add(row,polyop(prim[i+1],'d'))
        if i==2:add(row,polyop(rho,'r'))
        assert row==(multiply_vacuum(tree) if i==0 else {})
    q=[polyop(f,'fan') for f in prim]
    assert not q[0] and not q[3]
    path=HERE/'primitive.json'
    if write:
        corrections=reconstruct_terms(q)
    else:
        corrections={k:decode(v) for k,v in json.loads(path.read_text())['solution'].items()}
    columns=[multiply_vacuum(T1),{},corrections['K2'],corrections['K3']]
    sizes=[]
    for i,column in enumerate(columns):
        contractions(column)
        row=polyop(column,'q')
        sizes.append([len(row),len(q[i])])
        add(row,q[i])
        if i<3:
            delta=polyop(columns[i+1],'d')
            sizes[-1].append(len(delta))
            add(row,delta)
        if i in (1,2):
            relative=polyop(corrections['rho'+str(i)],'r')
            sizes[-1].append(len(relative))
            add(row,relative)
        assert row==(multiply_vacuum(target) if i==0 else {})
    data=dict(quadratics=quadratic_checks(),components=primitive.run(),rhs=encode(target),first_trace=encode(T1),
              sizes=sizes,solution={k:encode(v) for k,v in corrections.items()})
    text=json.dumps(data,indent=2,sort_keys=True)+'\n'
    if write:path.write_text(text)
    else:assert text==path.read_text()
    print("Rational primitive verified",sizes,{k:len(v) for k,v in corrections.items()})

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    run(parser.parse_args().write)
