"""Independent original-circuit checks of the bivalent zero-source identity.

The proof is the exact series Schur complement. At each checked time vector
the complete response derivative, for every remaining source, vanishes in
the direction dt_e=1, dt_f=-1. No polynomial path chart is used here.
"""

import argparse
import json
from pathlib import Path
import random
import sys

from flint import fmpq, fmpq_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
sys.path.insert(0,str(HERE.parent))
sys.path.insert(0,str(ROOT/'code'))
from colours import trees
from htk import Graph


def check():
    rows=[]
    coefficient_count=0
    output_count=0
    for n in range(1,6):
        for tree in trees(n):
            graph=Graph(2*n+2,tree.edges)
            edges=list(graph.edges)
            size=graph.root
            incidence=fmpq_mat([[int(u==v)-int(w==v) for v in range(size)] for u,w in edges])
            cycles=graph.fundamental_cycles()
            rng=random.Random(510000+1000*n+int(tree.name.split('.')[1]))
            points=[]
            for repetition in range(2):
                times=[rng.randrange(1,10) for edge in edges]
                conductance=fmpq_mat([[fmpq(1,times[i]) if i==j else 0 for j in range(graph.ne)]
                                     for i in range(graph.ne)])
                laplacian=incidence.transpose()*conductance*incidence
                inverse=laplacian.inv()
                response=conductance*incidence*inverse
                ranks={}
                for output in tree.outputs:
                    pair=[i for i,(u,v) in enumerate(edges) if output in (u,v)]
                    assert len(pair)==2
                    first,second=pair
                    derivative=fmpq_mat(graph.ne,graph.ne)
                    derivative[first,first]=-fmpq(1,times[first]**2)
                    derivative[second,second]=fmpq(1,times[second]**2)
                    dlap=incidence.transpose()*derivative*incidence
                    dresponse=derivative*incidence*inverse-response*dlap*inverse
                    assert all(dresponse[e,v]==0 for e in range(graph.ne)
                               for v in range(size) if v!=output)
                    assert any(dresponse[e,output]!=0 for e in range(graph.ne))
                    coefficient_count+=graph.ne*(size-1)
                    sources=fmpq_mat([[rng.randrange(-4,5) if v in tree.outputs and v!=output else 0
                                       for a in range(3)] for v in range(size)])
                    currents=response*sources
                    forms=fmpq_mat([[cycles[r][e]*currents[e,a] for e in range(graph.ne)]
                                    for a in range(3) for r in range(n)])
                    rank=forms.rank()
                    assert rank<3*n
                    ranks[str(output)]=rank
                    output_count+=1
                points.append({"times":times,"original_form_ranks":ranks})
            rows.append({"graph":tree.name,"original_edges":[list(e) for e in edges],"points":points})
    result={"graphs":rows,"graph_count":len(rows),"zero_source_checks":output_count,
            "response_coefficient_checks":coefficient_count,"nonzero_source_controls":output_count}
    assert result['graph_count']==72 and output_count==938 and coefficient_count==131976
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check()
    path=HERE/'zero_source.json'
    if args.write:
        path.write_text(json.dumps(result,indent=2)+'\n')
    else:
        assert json.loads(path.read_text())==result
    print('72 original rooted graphs; 938 zero-source ranks; 131976 source-response derivatives; 938 nonzero-source controls.')


if __name__=='__main__':
    main()
