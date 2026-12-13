"""Join complementary minors without storing the last wide determinant layers."""
import networkx as nx
from minor import SparseEngine


class JoinedEngine(SparseEngine):
    def _determinant(self, matrix, ctx):
        if len(matrix)<12:
            return super()._determinant(matrix,ctx)
        n = len(matrix)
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
        if hasattr(self, 'shares'):
            assert n==24 and len(blocks)==1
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
        while len(remain)>getattr(self, "suffix", 5):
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
            if sum(map(len,active.values()))>getattr(self, "budget", 4800000):
                raise OverflowError('Try another cycle tree')
        result = ctx.constant(0)
        while active:
            mask,left = active.popitem()
            cols = [j for j in range(n) if not (mask >> j & 1)]
            parity = sum((mask>>(j+1)).bit_count() for j in cols)
            right = super()._determinant([[matrix[k][j] for j in cols] for k in sorted(remain)],ctx)
            if right:
                value = self.contract(left,right) if hasattr(self,'shares') else left*right
                result += (-1)**parity*value
        return result


class IntegratedEngine(JoinedEngine):
    """Integrate four series shares as soon as the two complementary minors meet."""

    def contract(self,left,right):
        from math import factorial
        variables = self.shares
        # Integrating the first variable before expanding the large product
        # uses the matrix of moments 1/(r+s+1). Remaining shares are ordinary
        # antiderivatives at 1, with zero constant. Scale each by 9!.
        scale = factorial(9)
        j = variables[0]
        def coefficients(f):
            degree = int(f.degrees()[j])
            if degree>4:
                raise ArithmeticError('Nonlinear share variation of rank above four')
            for r in range(degree+1):
                c = f.subs({j:0})
                yield c
                if r<degree:
                    f = f.derivative(j)//(r+1)
        weights = list(coefficients(right))
        result = left.context().constant(0)
        for r,c in enumerate(coefficients(left)):
            if not c:
                continue
            inner = sum((scale//(r+s+1))*d for s,d in enumerate(weights))
            v = c*inner
            for h in variables[1:]:
                b,v = v.integral(h)
                assert scale % int(b)==0
                v = v.subs({h:1})*(scale//int(b))
            result += v
        return result
