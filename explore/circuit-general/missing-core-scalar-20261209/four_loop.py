"""Exact four-loop cut reduction and dimension transport with FORM/FORCER.

The input is a five-loop vacuum graph with an ordered edge list.  This module
never identifies a master reduction or an unevaluated Laurent series with a
period value.  Period evaluation requires sufficient master depth and exact
cancellation of all negative powers of the regulator.
"""

from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import json
import re
import subprocess
import time

from flint import fmpq_poly
import networkx as nx
import sympy as sp


REGULATOR = sp.Symbol("ep")
FIELD = sp.QQ.old_frac_field(REGULATOR)


def read_vectors(text):
    text = "".join(text.split()).replace("\\", "")
    if text == "0":
        return {}
    matches = list(re.finditer(r"([^+]+?)\*tag\^(\d+)\*rat\(([^,]+),([^()]+)\)", text))
    if "+".join(match.group(0) for match in matches) != text:
        raise ArithmeticError("Unexpected or unresolved FORCER output.")
    rows = defaultdict(dict)
    for match in matches:
        master, tag, numerator, denominator = match.groups()
        row = rows[int(tag) - 2]
        if master in row:
            raise ArithmeticError("Duplicate master coefficient.")
        row[master] = [numerator, denominator]
    return dict(rows)


@cache
def shifted_polynomial(source, shift):
    if not re.fullmatch(r"[+\-0-9*ep^]+", source):
        raise ValueError("Unexpected rational coefficient.")
    matches = list(re.finditer(r"([+-]?)(?:(\d+)\*)?ep(?:\^(\d+))?|([+-]?\d+)", source))
    if "".join(match.group(0) for match in matches) != source:
        raise ValueError("Incomplete polynomial parse.")
    coefficients = {}
    for match in matches:
        sign, coefficient, exponent, constant = match.groups()
        power = 0 if constant else int(exponent or 1)
        if power in coefficients:
            raise ValueError("Duplicate polynomial power.")
        coefficients[power] = int(constant) if constant else (-1 if sign == "-" else 1) * int(coefficient or 1)
    polynomial = fmpq_poly([coefficients.get(i, 0) for i in range(max(coefficients) + 1)])
    return polynomial(fmpq_poly([-shift, 1]))


def rational(pair, shift=0):
    numerator, denominator = (shifted_polynomial(source, shift) for source in pair)
    return FIELD((list(reversed(numerator.coeffs())) or [0], list(reversed(denominator.coeffs()))))


def inverse(matrix):
    size = len(matrix)
    work = [list(row) + [FIELD(int(i == j)) for j in range(size)] for i, row in enumerate(matrix)]
    for column in range(size):
        pivot = next((i for i in range(column, size) if work[i][column]), None)
        if pivot is None:
            raise ArithmeticError("The ordinary integrals do not span the master space.")
        work[column], work[pivot] = work[pivot], work[column]
        scale = work[column][column]
        work[column] = [value / scale for value in work[column]]
        for i in range(size):
            if i != column and work[i][column]:
                scale = work[i][column]
                work[i] = [value - scale * basis for value, basis in zip(work[i], work[column])]
    return [row[size:] for row in work]


def multiply(vector, matrix):
    return [sum((value * row[j] for value, row in zip(vector, matrix)), FIELD.zero)
            for j in range(len(matrix[0]))]


def valuation(value):
    def order(polynomial):
        return next(i for i, coefficient in enumerate(reversed(polynomial.to_list())) if coefficient)
    return order(value.numer()) - order(value.denom())


class FourLoopCut:
    def __init__(self, edges, cut, folder, executable, forcer, timeout=180,
                 diamond_method=None, triangle_method=None):
        self.edges = tuple(tuple(edge) for edge in edges)
        if (not self.edges or any(len(edge) != 2 for edge in self.edges)
                or any(not isinstance(vertex, int) or isinstance(vertex, bool) or vertex < 0
                       for edge in self.edges for vertex in edge)
                or any(u == v for u, v in self.edges)
                or len({frozenset(edge) for edge in self.edges}) != len(self.edges)
                or not isinstance(cut, int) or isinstance(cut, bool) or not 0 <= cut < len(self.edges)):
            raise ValueError("This backend requires a simple loopless graph and a valid cut edge.")
        labels = {vertex for edge in self.edges for vertex in edge}
        if labels != set(range(len(labels))):
            raise ValueError("Vertex labels must be consecutive nonnegative integers.")
        self.cut = cut
        self.order = (cut,) + tuple(i for i in range(len(edges)) if i != cut)
        self.folder = Path(folder).resolve()
        self.folder.mkdir(parents=True, exist_ok=True)
        self.executable = Path(executable).resolve()
        self.forcer = Path(forcer).resolve()
        self.timeout = timeout
        if diamond_method not in (None, 1, 2, 3):
            raise ValueError("FORCER's diamond method must be 1, 2 or 3.")
        self.diamond_method = diamond_method
        if triangle_method not in (None, 1, 2, 3):
            raise ValueError("FORCER's triangle method must be 1, 2 or 3.")
        self.triangle_method = triangle_method
        self.timings = {}
        source_digest = sha256()
        for path in sorted([self.forcer / "forcer.h"] + [path for path in (self.forcer / "forcer").iterdir()
                                                        if path.suffix in (".h", ".prc")]):
            source_digest.update(str(path.relative_to(self.forcer)).encode() + b"\0")
            source_digest.update(path.read_bytes())
        self.provenance = {
            "form_executable_sha256": sha256(self.executable.read_bytes()).hexdigest(),
            "forcer_sources_sha256": source_digest.hexdigest(),
            "form_version": subprocess.check_output([str(self.executable), "-v"], text=True).strip(),
        }
        graph = nx.Graph(edges)
        if len(edges) - len(graph) + 1 != 5:
            raise ValueError("The uncut graph must have five loops.")
        cut_graph = graph.copy()
        cut_graph.remove_edge(*edges[cut])
        if not nx.is_connected(cut_graph):
            raise ValueError("The cut edge is a bridge.")
        for name in ("forcer.h", "forcer"):
            target = self.folder / name
            if not target.exists():
                target.symlink_to(self.forcer / name, target_is_directory=name == "forcer")
            elif target.resolve() != (self.forcer / name).resolve():
                raise ValueError("The work directory is linked to a different FORCER installation.")
        incident = [[] for _ in range(max(graph) + 1)]
        for i, edge in enumerate(self.order):
            u, v = self.edges[edge]
            momentum = "Q" if i == 0 else f"p{i}"
            incident[u].append(momentum)
            incident[v].append("-" + momentum)
        self.vertices = "*".join("vx(" + ",".join(row) + ")" for row in incident)
        tree = nx.minimum_spanning_tree(cut_graph)
        chords = [i for i, edge in enumerate(self.order) if i and not tree.has_edge(*self.edges[edge])]
        if len(chords) != 4:
            raise ArithmeticError("The cut does not have four independent loop momenta.")
        momenta = ["Q"] + [f"p{i}" for i in chords]
        terms = []
        for permutation in permutations(range(5)):
            inversions = sum(permutation[i] > permutation[j] for i in range(5) for j in range(i + 1, 5))
            terms.append(("-" if inversions % 2 else "+") + "*".join(
                momentum + "." + momenta[j] for momentum, j in zip(momenta, permutation)))
        self.gram = "(" + "".join(terms) + ")"

    def propagators(self, powers):
        return "*".join(f"1/(p{i}.p{i})^{power}" for i, power in enumerate(powers, 1) if power) or "1"

    def run(self, name, terms, options="", statistics=False):
        expression = "\n+".join(f"tag^{i + 2}*({term})" for i, term in terms)
        configuration = ("" if self.diamond_method is None else
                         f'#define DIAMONDSMETHOD "{self.diamond_method}"\n')
        configuration += ("" if self.triangle_method is None else
                          f'#define TRIANGLESMETHOD "{self.triangle_method}"\n')
        source = ("#-\n" + ("" if statistics else "Off Statistics;\n") + configuration + "#include- forcer.h\nS tag;\nL F=" + self.vertices
                  + "*(" + expression + ");\n#call Forcer(" + options + ")\n"
                  + f'#write <{name}.out> "%E",F\n.end\n')
        job, result = self.folder / (name + ".frm"), self.folder / (name + ".out")
        manifest = self.folder / (name + ".manifest.json")
        expected = {**self.provenance, "input_sha256": sha256(source.encode()).hexdigest()}
        if (job.exists() and job.read_text() == source and result.exists() and manifest.exists()
                and json.loads(manifest.read_text()) == {**expected, "output_sha256": sha256(result.read_bytes()).hexdigest()}):
            return result.read_text()
        job.write_text(source)
        result.unlink(missing_ok=True)
        start = time.monotonic()
        with (self.folder / (name + ".log")).open("w") as log:
            subprocess.run([str(self.executable), "-q", job.name], cwd=self.folder,
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=self.timeout)
        self.timings[name] = time.monotonic() - start
        manifest.write_text(json.dumps({**expected, "output_sha256": sha256(result.read_bytes()).hexdigest()},
                                       indent=2) + "\n")
        return result.read_text()

    def discover_basis(self):
        edge_count = len(self.edges) - 1
        terms = [(mask, self.propagators([(mask >> i) & 1 for i in range(edge_count)]))
                 for mask in range(1 << edge_count)]
        pinches = read_vectors(self.run("pinches", terms))
        self.masters = sorted({master for row in pinches.values() for master in row})
        prime, point = 1000000007, 17
        echelon, pivots, masks = [], [], []
        for mask, row in sorted(pinches.items()):
            vector = []
            for master in self.masters:
                if master not in row:
                    vector.append(0)
                    continue
                value = rational(row[master])
                def evaluate(polynomial):
                    total = 0
                    for coefficient in polynomial.to_list():
                        total = (total * point + int(coefficient.numerator)
                                 * pow(int(coefficient.denominator), -1, prime)) % prime
                    return total
                vector.append(evaluate(value.numer()) * pow(evaluate(value.denom()), -1, prime) % prime)
            for pivot, previous in zip(pivots, echelon):
                scale = vector[pivot]
                vector = [(value - scale * coefficient) % prime for value, coefficient in zip(vector, previous)]
            if not any(vector):
                continue
            pivot = next(i for i, value in enumerate(vector) if value)
            scale = pow(vector[pivot], -1, prime)
            echelon.append([value * scale % prime for value in vector])
            pivots.append(pivot)
            masks.append(mask)
        if len(masks) != len(self.masters):
            raise ArithmeticError("Unit-power pinches do not supply a complete basis.")
        self.masks = masks
        self.basis_rows = [pinches[mask] for mask in masks]
        self.ordinary = [self.propagators([(mask >> i) & 1 for i in range(edge_count)]) for mask in masks]
        # The modular calculation selects candidates only.  This exact inverse
        # verifies their independence over the rational-function field.
        inverse([self.vector(row, 0) for row in self.basis_rows])
        inserted = read_vectors(self.run("gram", [(i, expression + "*" + self.gram)
                                                 for i, expression in enumerate(self.ordinary)]))
        self.gram_rows = [inserted.get(i, {}) for i in range(len(masks))]
        for row in self.gram_rows:
            self.vector(row, 0)
        return {"masters": self.masters, "ordinary_masks": self.masks,
                "basis_rows": self.basis_rows, "gram_rows": self.gram_rows}

    def vector(self, row, shift):
        if not row.keys() <= set(self.masters):
            raise ArithmeticError("The reduction contains masters outside the verified basis.")
        return [rational(row[master], shift) if master in row else FIELD.zero for master in self.masters]

    @cache
    def basis_inverse(self, shift):
        return inverse([self.vector(row, shift) for row in self.basis_rows])

    def transport(self, row, shifts):
        if not isinstance(shifts, int) or isinstance(shifts, bool) or shifts < 0:
            raise ValueError("Dimension transport needs a nonnegative integer number of shifts.")
        vector = self.vector(row, shifts)
        for shift in range(shifts, 0, -1):
            coordinates = multiply(vector, self.basis_inverse(shift))
            gram = [self.vector(row, shift - 1) for row in self.gram_rows]
            dimension = FIELD([-2, 4 + 2 * (shift - 1)])
            factor = FIELD(16) / prod((dimension - FIELD(i) for i in (1, 2, 3, 4)), start=FIELD.one)
            vector = [factor * value for value in multiply(coordinates, gram)]
        return multiply(vector, self.basis_inverse(0))

    def evaluate_row(self, row, shifts):
        coordinates = self.transport(row, shifts)
        # Combine the ordinary integrals before any Laurent expansion: their
        # coordinates can have stronger spurious poles than the complete
        # master coefficients.  FORCER then expands only the combined result.
        vector = multiply(coordinates, [self.vector(row, 0) for row in self.basis_rows])
        need = max([0] + [-valuation(value) for value in vector if value])
        if need > 5:
            raise ArithmeticError("The complete master coefficient exceeds the verified Laurent budget.")
        def polynomial(value):
            terms = []
            for power, coefficient in enumerate(reversed(value.to_list())):
                if coefficient:
                    terms.append(f"({coefficient})" + (f"*ep^{power}" if power else ""))
            return "+".join(terms) or "0"
        terms = [f"rat({polynomial(value.numer())},{polynomial(value.denom())})*({ordinary})"
                 for value, ordinary in zip(coordinates, self.ordinary) if value]
        if not terms:
            return sp.Integer(0), 0
        output = self.run("finite_" + str(shifts), [(0, "+".join(terms))], "msbarexpand=4,keepzeta2")
        expression = sp.expand(sp.sympify("".join(output.split()).replace("\\", "").replace("^", "**")))
        tag = sp.Symbol("tag")
        expression = sp.expand(expression / tag**2)
        if any(str(symbol).startswith("ALARM") for symbol in expression.free_symbols):
            raise ArithmeticError("FORCER reported unavailable master coefficients.")
        allowed = {REGULATOR} | {sp.Symbol("z" + str(i)) for i in range(2, 13)} | {
            sp.Symbol(name) for name in ("z5z3", "z7z3", "z5z3z3", "z9z3", "z6z4z1z1")}
        if expression.atoms(sp.Function) or not expression.free_symbols <= allowed:
            raise ArithmeticError("The finite result contains an unresolved master or unknown symbol.")
        if not (expression * REGULATOR**20).is_polynomial(REGULATOR) or tag in expression.free_symbols:
            raise ArithmeticError("Incomplete finite master expansion.")
        if any(expression.coeff(REGULATOR, power) for power in range(-20, 0)):
            raise ArithmeticError("The complete period still has a regulator pole.")
        return expression.coeff(REGULATOR, 0), need

    def period_rows(self, powers):
        terms = [(i, self.propagators([alpha[edge] for edge in self.order[1:]]))
                 for i, alpha in enumerate(powers)]
        return read_vectors(self.run("periods", terms))

    def period(self, alpha, q):
        if (not isinstance(q, int) or isinstance(q, bool) or q < 2
                or len(alpha) != len(self.edges)
                or any(not isinstance(power, int) or isinstance(power, bool) or power < 1 for power in alpha)
                or sum(alpha) != 5 * q):
            raise ValueError("The scalar period is not projectively homogeneous.")
        for mask in range(1, (1 << len(self.edges)) - 1):
            selected = [i for i in range(len(self.edges)) if mask >> i & 1]
            subgraph = nx.Graph(self.edges[i] for i in selected)
            loops = len(selected) - len(subgraph) + nx.number_connected_components(subgraph)
            if sum(alpha[i] for i in selected) <= q * loops:
                raise ValueError("The original scalar integral has a divergent proper edge face.")
        row = self.period_rows([alpha]).get(0, {})
        value, need = self.evaluate_row(row, q - 2)
        normalization = sp.Rational(prod(factorial(power - 1) for power in alpha), factorial(q - 1))
        return sp.expand(normalization * value), need
