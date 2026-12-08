"""n = 1 planar normalization: boundary Q_1 tr(g^1 b_1) versus bulk flux bracket of E_1 = w_1 d/dw_1.

Boundary [src LLC eq. (2-26), Paper III Sec. open (a)]:
  Q_1 tr(g^1 b_1) = g^2 N/(64 pi^2) tr(d_{+a} c d_+^a c),  d_{+a} = -2 d/dx^{+a} (LLC l.257),
  plane wave phi_p = exp(-p_{+a} x^{+a}/2): d_{+a} phi_p = p_{+a} phi_p, [pq] = p_{+a} q_+^a, eps^{+-} = -1.
Bulk [flux_derived_kernel.py functions, imported unchanged]: z1 = x^{++}, z2 = x^{+-}, F = xi_z1 xi_z2/(w1w2w3).
Dictionary I_0 used (stated, not derived):
  (i)  E_i = w_i d/dw_i <-> tr(g^i b_i)  (both generate the Cartan of GL(3) with unit weight; residue
       normalization of source_residue.py: residue(mode_ij ^ source_ij ^ H) = h_j - h_i),
  (ii) bulk function phi restricted to C^2 <-> g c (unit gauge parameter, Q_0(gc) = -(gc)^2),
  (iii) Laurent scalar f e^{kz} <-> e^{kz} dz1 dz2 <-> dz1dz2-component of tr(dC)^2  (NOTE.md Sec. 2),
  (iv) tr(DE) <-> 1, hbar = c lam, flux N F <-> Phi = kappa lam N per empty face."""
import sys, json, importlib.util, itertools
from fractions import Fraction
import sympy as sp

spec = importlib.util.spec_from_file_location(
    'fdk', '/Users/libotao/claude_work/holomorphic-topological-feynman-diagrams/explore/twisted-holography-N4/quantum_bulk_effects/bulk/flux_derived_kernel.py')
fdk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fdk)
OK = True
LOG = {}

# ---- bulk: [[F, E_1]] and the double bracket on monomials -> plane waves ----
flux = fdk.term((0, 0, -1, -1, -1), 3)
E1 = fdk.term((0, 0, 1, 0, 0), 1 << 2)            # w1 d/dw1
br1 = fdk.bracket(flux, E1)
print('[F, w1 d/dw1] =', br1, ' (= F):', br1 == flux)
OK &= br1 == flux
for i in range(3):
    Ei = fdk.term(tuple(1 if j == 2 + i else 0 for j in range(5)), 1 << (2 + i))
    OK &= fdk.bracket(flux, Ei) == flux
offd = [fdk.bracket(flux, fdk.term(tuple(1 if j == 2 + jj else 0 for j in range(5)), 1 << (2 + ii)))
        for ii, jj in itertools.permutations(range(3), 2)]
print('[F, w_j d/dw_i], i != j: all without scalar part (tangent bivector only):', all(all(k[1] & 3 for k in b) for b in offd))
# monomial kernel: [[F, z1^a z2^b], z1^c z2^d] = -(ad-bc) z1^{a+c-1} z2^{b+d-1} f
z1, z2, p1, p2, q1, q2, N = sp.symbols('z1 z2 p1 p2 q1 q2 N')
mono_ok = True
for a, b, c, d in itertools.product(range(4), repeat=4):
    act = fdk.bracket(fdk.bracket(flux, fdk.term((a, b, 0, 0, 0))), fdk.term((c, d, 0, 0, 0)))
    exp_ = fdk.term((a + c - 1, b + d - 1, -1, -1, -1), coefficient=-(a * d - b * c))
    mono_ok &= act == exp_
print('monomial kernel -(ad-bc) z^(a+c-1,b+d-1) f, 256 cases:', mono_ok)
OK &= mono_ok
# bilinear differential operator B(phi,psi) = -(d1 phi d2 psi - d2 phi d1 psi) f, plane waves
phi = sp.exp(-(p1 * z1 + p2 * z2) / 2)
psi = sp.exp(-(q1 * z1 + q2 * z2) / 2)
Bbulk = sp.simplify(-N * (sp.diff(phi, z1) * sp.diff(psi, z2) - sp.diff(phi, z2) * sp.diff(psi, z1)) / (phi * psi))
# [pq] = p_a q^a with q^{+} = eps^{+-} q_- = -q2, q^{-} = eps^{-+} q_+ = q1
pq = p1 * (-q2) + p2 * q1
print('bulk {{NF,phi_p},phi_q} / (f phi_{p+q}) =', sp.factor(Bbulk), ' = (N/4)[pq]:', sp.simplify(Bbulk - N * pq / 4) == 0)
OK &= sp.simplify(Bbulk - N * pq / 4) == 0

# ---- boundary: eps1 eps2 coefficient of tr(d_a c d^a c), c = eps1 D phi_p + eps2 E phi_q ----
def gmul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            if set(ma) & set(mb):
                continue
            seq = list(ma) + list(mb)
            s = 1
            for i in range(len(seq)):
                for j in range(i + 1, len(seq)):
                    if seq[i] > seq[j]:
                        s = -s
            m = tuple(sorted(seq))
            out[m] = out.get(m, 0) + s * ca * cb
    return out


# c components: list of (grassmann, colour symbol, lower momentum (p_+, p_-))
trDE, trED = sp.symbols('trDE trED')
cs = [({(1,): 1}, 'D', (p1, p2)), ({(2,): 1}, 'E', (q1, q2))]
up = lambda k: (-k[1], k[0])            # k^{+} = -k_-, k^{-} = k_+
tot = 0
for (g1, c1, k1), (g2, c2, k2) in itertools.product(cs, cs):
    gg = gmul(g1, g2)
    contr = k1[0] * up(k2)[0] + k1[1] * up(k2)[1]
    col = {('D', 'E'): trDE, ('E', 'D'): trDE, ('D', 'D'): 0, ('E', 'E'): 0}[(c1, c2)]
    tot += gg.get((1, 2), 0) * contr * col
print('boundary: eps1 eps2 coefficient of tr(d_a c d^a c) =', sp.factor(tot), ' = 2[pq] tr(DE):', sp.simplify(tot - 2 * pq * trDE) == 0)
OK &= sp.simplify(tot - 2 * pq * trDE) == 0

# ---- dictionary (iii): dz1dz2-component of tr(dC dC) at theta = 0 versus tr(d_a c d^a c) ----
# generators: 1 eps1, 2 eps2, 3 dz1, 4 dz2 (all odd); C = eps1 D phi_p + eps2 E phi_q at theta=0
# dC = dz1 d_{z1} C + dz2 d_{z2} C, d_{z_i} = -1/2 d_{+a_i}: d_{z_i} phi_p = -p_i/2 phi_p
dC = []
for (g, col, k) in cs:
    for i, dz in ((0, 3), (1, 4)):
        dC.append((gmul({(dz,): 1}, g), col, -k[i] / 2))
tr2 = 0
for (ga, ca, va), (gb, cb, vb) in itertools.product(dC, dC):
    gg = gmul(ga, gb)
    col = {('D', 'E'): trDE, ('E', 'D'): trDE}.get((ca, cb), 0)
    tr2 += gg.get((1, 2, 3, 4), 0) * va * vb * col
ratio = sp.simplify(tr2 / tot)
print('dz1dz2 eps1eps2 coefficient of tr(dC)^2 / that of tr(d_a c d^a c) =', ratio)
LOG['trdC2_over_trdcdc'] = str(ratio)

# ---- kappa ----
g, hb, lam, c, kap, pi = sp.symbols('g hbar lambda c kappa pi', positive=True)
bdy = hb * g ** 2 * N / (64 * pi ** 2) * 2 * pq            # eps1 eps2 tr(DE) coefficient, c-plane waves
bdy_phi = bdy / g ** 2                                    # I_0 (ii): phi <-> g c, each c -> phi/g
bulk = kap * lam * N / 4 * pq                             # flux N F -> Phi = kappa lam N
sol = sp.solve(sp.Eq(bdy_phi.subs(hb, c * lam), bulk), kap)[0]
sol_c = sp.solve(sp.Eq(bdy.subs(hb, c * lam), bulk), kap)[0]
print('kappa (I_0: phi <-> g c) =', sol, ';  kappa (phi <-> c) =', sol_c)
OK &= sp.simplify(sol - c / (8 * pi ** 2)) == 0
LOG.update({'kappa_phi_gc': str(sol), 'kappa_phi_c': str(sol_c), 'bulk_kernel': 'N/4 [pq]', 'boundary_kernel': 'hbar g^2 N/(32 pi^2) [pq] tr(DE)'})
six = 6 * sol ** 2
print('A_{1,0}/A_{0,2} = 6 kappa^2 =', sp.simplify(six), '(same I_0; boundary 6 from Q_2 tr(b1b2b3g^I))')
LOG['six_kappa_sq'] = str(sp.simplify(six))

# ---- what the n=1 match does not fix: the dual of tr(g^1 b_1) is not a bulk state ----
# Q_0 on two-letter traces tr(g^i b_i): all equal tr(g1[g2,g3]) -> differences closed, Konishi not.
print('Q_0 tr(g^i b_i) = tr(g^i [g^j,g^k]) = tr(g1[g2,g3]) for (i,j,k) cyclic; K = sum_i tr(g^i b_i): Q_0 K = 3 tr(g1[g2,g3]) != 0')
json.dump(LOG, open(sys.argv[1] if len(sys.argv) > 1 else 'kappa_n1.json', 'w'), indent=1)
print('ALL_OK' if OK else 'FAIL')
