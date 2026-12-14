"""Odd-order sign-reversing block tests on the original two-ground graph."""
from collections import Counter
from pathlib import Path
import json

from graph import edges


def ranks(g):
    E=edges(g)
    blocks=[{i} for i in range(len(E))]
    tree={i:[] for i in range(-2,len(g))}
    chords=[]
    for k,(a,b) in enumerate(E):
        todo=[(a,None,set())]
        while todo:
            x,parent,path=todo.pop()
            if x==b:
                path.add(k)
                new=set().union(*(blocks[i] for i in path))
                for i in new:blocks[i]=new
                chords.append(k)
                break
            for y,i in tree[x]:
                if parent!=i:todo.append((y,i,path|{i}))
        else:
            tree[a].append((b,k))
            tree[b].append((a,k))
    return tuple(sorted(Counter(min(blocks[i]) for i in chords).values()))


def census(n):
    path=Path('../weights.json' if n<5 else 'weights.json')
    count=Counter()
    nonzero=Counter()
    example={}
    for code,entry in json.loads(path.read_text())['weights'].items():
        if len(code)!=2*n or entry['method']!='integral':continue
        g=tuple((int(a),int(b)) for a,b in zip(code[::2],code[1::2]))
        sig=ranks(g)
        assert sum(sig)==n-1
        count[sig]+=1
        if entry['raw']!='0':
            assert all(r%2==0 for r in sig)
            nonzero[sig]+=1
            example.setdefault(sig,[code,entry['raw']])
    return [{'ranks':list(k),'direct':count[k],'nonzero':nonzero[k],
             'first_nonzero':example.get(k)} for k in sorted(count)]


if __name__=='__main__':
    results={n:census(n) for n in (1,3,5)}
    s=json.dumps(results,indent=2)+'\n'
    print(s,end='')
    assert s==Path('blocks.json').read_text()
