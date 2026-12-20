"""Lead control for A57. Require arbitrary component test forms, not just a kinetic term."""

import io
from contextlib import redirect_stdout
from itertools import product

with redirect_stdout(io.StringIO()):
    import bv as p


def signs_on_each_degree(form, signs):
    return p.add(*(p.mul(s, p.degree(form, j)) for j, s in enumerate(signs)))


def pairing_test(field, dual, output_parity):
    # The form paired with b is even, that paired with beta is odd.
    terms = []
    for j, basis in enumerate((p.mul(1), p.t, p.u, p.mul(p.t, p.u))):
        name = "test" + str(j)
        if output_parity ^ int(j in (1, 2)):
            p.odd.add(name)
        terms.append(p.mul(basis, p.var(name)))
    survivors = []
    for signs in product((1, -1), repeat=3):
        changed = signs_on_each_degree(dual, signs)
        matches = []
        for term in terms:
            density = p.mul(term, changed) if output_parity else p.mul(changed, term)
            actual = p.bracket(p.integral(density), field)
            assert actual in (term, p.mul(-1, term))
            matches.append(1 if actual == term else -1)
        if signs == (1, 1, 1):
            assert matches == [-1, 1, 1, -1]
            print("Printed pairing ratios on 1,t,u,tu:", matches)
        if matches == [1] * 4:
            survivors.append(signs)
    assert survivors == [(-1, 1, -1)]
    print("Degree sign test, unique passing triple out of eight:", survivors[0])
    return signs_on_each_degree(dual, survivors[0])


b_control = pairing_test(p.c, p.b, 0)
beta_control = pairing_test(p.gamma, p.beta, 1)
action = p.integral(
    p.add(p.mul(b_control, p.dbar(p.c)), p.mul(p.dbar(p.gamma), beta_control))
)
for form in (p.c, b_control, p.gamma, beta_control):
    assert p.bracket(action, form) == p.dbar(form)
    assert not p.bracket(action, p.bracket(action, form))
print("Kinetic control: 4/4 full fields and 4/4 squares")
