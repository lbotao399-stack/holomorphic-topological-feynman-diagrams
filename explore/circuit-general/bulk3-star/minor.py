"""A subset expansion of the original linear determinant with structural zeros."""
import networkx as nx
from bulk3_periods import Bulk3Periods


class SparseEngine(Bulk3Periods):
    def _determinant(self, matrix, ctx):
        n = len(matrix)
        if n < 6:
            return super()._determinant(matrix, ctx)
        support = nx.Graph()
        support.add_nodes_from(range(2*n))
        support.add_edges_from((i,n+j) for i,row in enumerate(matrix) for j,x in enumerate(row) if x)
        match = nx.bipartite.maximum_matching(support, range(n))
        if len(match) != 2*n:
            return ctx.constant(0)
        cols = [match[i]-n for i in range(n)]
        directed = nx.DiGraph((i,match[n+j]) for i,row in enumerate(matrix)
                              for j,x in enumerate(row) if x)
        blocks = list(nx.strongly_connected_components(directed))
        if len(blocks) > 1:
            value = ctx.constant((-1)**sum(x>y for i,x in enumerate(cols) for y in cols[i+1:]))
            for block in blocks:
                ids = sorted(block)
                value *= self._determinant([[matrix[i][cols[j]] for j in ids] for i in ids], ctx)
            return value
        rows = [{j:x for j,x in enumerate(row) if x} for row in matrix]
        remain = set(range(n))
        active = {0:ctx.constant(1)}
        seen = set()
        while remain:
            scores = []
            for i in remain:
                rest = {j for k in remain if k!=i for j in rows[k]}
                width = len((seen | rows[i].keys()) & rest)
                scores.append((width,len(rows[i].keys()-seen),len(rows[i]),i))
            i = min(scores)[-1]
            remain.remove(i)
            seen.update(rows[i])
            mandatory = sum(1 << j for j in seen - {j for k in remain for j in rows[k]})
            nxt = {}
            inversions = sum(k<i for k in remain)
            for mask,minor in active.items():
                for j,x in rows[i].items():
                    if mask >> j & 1:
                        continue
                    p = mask | (1<<j)
                    if p & mandatory != mandatory:
                        continue
                    sign = (-1)**((mask>>(j+1)).bit_count()+inversions)
                    nxt[p] = nxt.get(p,0) + sign*minor*x
            active = {p:v for p,v in nxt.items() if v}
            if sum(map(len,active.values())) > 1500000:
                raise OverflowError('Try another cycle tree')
        return active.get((1<<n)-1,ctx.constant(0))
