"""Compare the unsuppressed signed rows to the Cartan velocity at seven points."""
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from subprocess import check_output,run
from tempfile import TemporaryDirectory
import json,sys

from flint import fmpz_mat
import networkx as nx

HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/"explore/five-d-cs-costello/order-six/cartan"
sys.path.insert(0,str(SRC))
import soft

P=1000000007
CASES=(56,106,2145)


def build(tmp):
    # Use the old nineteen-edge exterior kernel without a velocity column.
    head=(SRC.parent/"color-spans/values.cpp").read_text().partition("int main()")[0]
    head=head.replace("F density(","int source[4][2];\nF density(")
    head=head.replace("constexpr int source[4][2]", "constexpr int unused[4][2]")
    driver="""
    int main(){
      prepare();
      int number;
      const int id[]={0,1,2,3};
      while(std::cin>>number){
        for(auto &c:cycle)for(auto &v:c){int x;std::cin>>x;v=x;}
        for(auto &c:flow)for(auto &v:c){int x;std::cin>>x;v=x;}
        for(auto &v:t)std::cin>>v.v;
        solve();
        while(number--){
          for(auto &s:source)for(auto &v:s)std::cin>>v;
          std::cout<<density(id).v<<"\\n";
        }
        assert(std::cin);
      }
    }
    """
    f=Path(tmp)/"raw.cpp"
    f.write_text(head+driver)
    run(["g++","-std=c++17","-O3","-fsanitize=signed-integer-overflow","-fno-sanitize-recover=all",
         str(f),"-o",str(f.with_suffix(""))],check=True)
    return f.with_suffix("")


def sign(a):
    return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])


def basis(edges):
    tree=nx.Graph()
    tree.add_nodes_from(range(14))
    chord=[]
    for i in reversed(range(19)):
        a,b=edges[i]
        if nx.has_path(tree,a,b):
            chord.append(i)
        else:
            tree.add_edge(a,b,k=i)
    def path(a,b):
        q=nx.shortest_path(tree,a,b)
        r=[0]*19
        for x,y in zip(q,q[1:]):
            i=tree[x][y]["k"]
            r[i]=1 if edges[i]==(x,y) else -1
        return r
    C=[]
    for i in chord:
        a,b=edges[i]
        v=path(b,a)
        v[i]=1
        C.append(v)
    B=[[int(i==a)-int(i==b) for a,b in edges] for i in range(13)]
    assert fmpz_mat(B)*fmpz_mat(C).transpose()==fmpz_mat(13,6)
    d=fmpz_mat(B+C).det()
    assert d
    if d<0:C[-1]=[-x for x in C[-1]]
    return sum(C+[path(i,13) for i in (10,11,12)],[])


def trace_match(order,trace,paired):
    words=[]
    for word in trace:
        c=[order[j] for j in word]
        i=c.index(min(c))
        words.append(c[i:]+c[:i])
    return sorted(words)==([[0,1],[2,3]] if paired else [[0,1,2,3]])


@cache
def shifts(h):
    entries=[]
    for w in permutations(range(4)):
        if w[h]:continue
        for pair in (0,1):
            for k,v in enumerate((-45,9,-1),1):
                for s in (1,-1):
                    x,y=(0,-s*k) if pair else (s*k,0)
                    src=[(x,y),(1,0),(0,1),(-1-x,-1-y)]
                    entries.append((w,pair,[b for j in w for b in src[j]],s*v*sign(w)))
    return entries


def replay(rows,graphs,colors):
    raw=[]
    coeff=[]
    data=[]
    reps=[]
    stats=Counter()
    for j,g,m,D,W in rows:
        core=[(c[0],c[-1]) for c in next(r for r in graphs if r['core']==g)['chains']]
        _,edges=soft.census.expanded_graph(core,[x+1 for x in m],10)
        edge={frozenset(e):i for i,e in enumerate(edges)}
        B,C,f=soft.frame(edges)
        key=[j]+sum(C+f+[W.get(str(d),[0]*36) for d in range(7)],[])
        data.append(' '.join(map(str,key)))
        target=nx.Graph(edges)
        reps.append(j)
        for graph,color in zip(graphs,colors,strict=True):
            if graph["core"]!=g:continue
            old=[e for c in graph['chains'] for e in zip(c,c[1:])]
            for h in range(4):
                small=nx.Graph(old)
                a,b=small.neighbors(h+10)
                small.remove_node(h+10)
                small.add_edge(a,b)
                iso=list(nx.isomorphism.GraphMatcher(small,target).isomorphisms_iter())
                if not iso:continue
                assert D==16*len(iso)
                stats["marked"]+=1
                frame=basis(old)
                probes=shifts(h)
                flat=[v for w,p,src,k in probes for v in src]
                weights=[]
                for w,p,src,k in probes:
                    terms=Counter()
                    for row in color['bare']:
                        if trace_match(w,row['trace'],p):
                            for d,c in row['rank_coefficients']:
                                terms[d]+=k*c
                    weights.append(terms)
                for move in sorted(iso,key=lambda x:sorted(x.items())):
                    stats["transports"]+=1
                    e=edge[frozenset((move[a],move[b]))]
                    for t in range(7):
                        R=[1+((17*j+15485863*t+491*i+83*i*i)*(129+193*i+13*i*j+t*77))%50003
                           for i in range(1,19)]
                        times=[]
                        for x,y in old:
                            if h+10 in (x,y):
                                part=1 if x==h+10 else 2
                                times.append(R[e]*part*pow(3,-1,P)%P)
                            else:
                                times.append(R[edge[frozenset((move[x],move[y]))]])
                        assert all(times)
                        raw.append(" ".join(map(str,[len(probes)]+frame+times+flat)))
                        scale=R[e]*(16//graph["aut"])*pow(60,-1,P)%P
                        coeff.append((j,t,scale,weights))
    with TemporaryDirectory() as tmp:
        exe=build(tmp)
        values=check_output([str(exe)],text=True,input="\n".join(raw)+"\n")
    entries=iter(map(int,values.split()))
    stats["shifted_values"]=len(values.split())
    direct=defaultdict(lambda:[0]*7)
    for j,t,scale,weights in coeff:
        for row in weights:
            value=next(entries)
            for d,c in row.items():
                direct[j,t][d]=(direct[j,t][d]+scale*c*value)%P
    assert next(entries,None) is None
    actual,digest=soft.modular(data)
    for j in reps:
        for t in range(7):
            assert direct[j,t]==actual[j][t],(j,t,direct[j,t],actual[j][t])
    return dict(tags=reps,counts=stats,prime=P,raw_sha256=sha256(values.encode()).hexdigest(),matched_sha256=digest)


if __name__=="__main__":
    archive=Path(sys.argv[1]).read_bytes()
    assert sha256(archive).hexdigest()==json.loads((SRC/"soft.json").read_text())["outputs_sha256"]
    rows=[r for r in map(json.loads,archive.splitlines()) if r[0] in CASES]
    assert len(rows)==len(CASES)
    print(json.dumps(replay(rows,soft.load("graphs_10"),soft.load("six_loop_colors")),indent=2))
