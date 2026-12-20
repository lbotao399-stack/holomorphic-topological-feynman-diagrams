#pragma once
// Literal (C.6-7) with C_2=0, C_1=-2. Restrict this control to the
// M_R=12 candidate. Its two b's have either distinct jets or no derivatives.
Sparse appendix(Test &t, const Poly &poly, bool reverse) {
    auto &bf = t.bf;
    auto &G = bf.G;
    assert(G.N == 2 && t.m == 2 && t.g == 4);
    Poly result{poly.length, {}};
    for (auto &[w, q] : poly.values) {
        assert(w[0] / 8 == bf.code(1, 0, 0) / 8);
        for (int i = 0; i < t.m; ++i)
            for (int j = i + 1; j < poly.length; ++j) {
                int left = w[i], right = w[j];
                if (reverse && j < t.m)
                    swap(left, right);
                auto [first, n1, n2] = bf.species[left / 8];
                auto [second, m1, m2] = bf.species[right / 8];
                assert(first);
                Word key{};
                int pos = 2;
                for (int h = 0; h < poly.length; ++h)
                    if (h != i && h != j)
                        key[pos++] = w[h];
                int sign = (j >= t.m && (j - t.m) % 2) ? -1 : 1;
                for (auto &p : G.chain[bf.colour(left)][bf.colour(right)]) {
                    for (int k = 0; k <= m1; ++k)
                        for (int l = 0; l <= m2; ++l) {
                            Q value = q * (-4 * sign * p.mult) * bf.choose(m1, k) * bf.choose(m2, l);
                            value /= (m1 + m2 + 2) * (k + l + 1) * (2 * G.N);
                            for (int mu = 0; mu < 2; ++mu) {
                                for (int alt = 0; alt <= second; ++alt) {
                                    key[0] = bf.code(alt, m1 - k + 1 - mu, m2 - l + mu) + p.c;
                                    key[1] = bf.code(second - alt, n1 + k + mu, n2 + l + 1 - mu) + p.d;
                                    result.add(key, (mu == alt ? 1 : -1) * value, bf.ghost);
                                }
                            }
                        }
                }
            }
    }
    return t.letters.coordinates(std::move(result), t.spaces[{1, 5}]);
}

Sparse next_tree(Test &t, const Sparse &value) {
    Sparse residual;
    for (auto &[i, v] : value)
        sparse_add(residual, t.bf.tree_column(t.spaces[{1, 5}], i, t.spaces[{1, 6}], 1, 5), v);
    return residual;
}

void control(Test &t, const string &label, const Poly &poly, const Q &expected) {
    auto standard = t.apply(t.letters.coordinates(poly, t.spaces[{2, 4}]), 2, 4);
    assert(next_tree(t, standard).empty());
    // Raw Cartan coefficient in the displayed order, before quotienting.
    Word monomial{};
    int j = 0;
    for (int letter : {t.bf.code(1, 0, 1), t.bf.code(0, 0, 1), t.bf.code(0, 1, 0), t.bf.code(0, 0, 2),
                       t.bf.code(0, 1, 1), t.bf.code(0, 3, 0)})
        monomial[j++] = letter + 2; // colour 2 = E_11-E_22
    auto &space = t.spaces[{1, 5}];
    assert(standard.at(space.tests.at(monomial)) == expected);
    // At n1=n2=0 the printed rule differs only by the common factor -2
    // with the determinant written in the 1,2 order. Check on the part
    // with both b's undifferentiated, before projecting to any quotient.
    Poly plain{poly.length, {}};
    for (auto &[w, v] : poly.values)
        if (w[1] / 8 == t.bf.code(1, 0, 0) / 8)
            plain.add(w, v, t.bf.ghost);
    auto flat = appendix(t, plain, false);
    assert(!flat.empty());
    sparse_add(flat, t.apply(t.letters.coordinates(plain, t.spaces[{2, 4}]), 2, 4), 2);
    assert(flat.empty());
    auto f = appendix(t, poly, false), r = appendix(t, poly, true);
    auto df = next_tree(t, f), dr = next_tree(t, r);
    Factor variation, obstruction;
    t.target.reduce(f);
    t.target.reduce(r);
    variation.eliminate({f, r}, t.spaces[{1, 5}].size(), all(2), false);
    obstruction.eliminate({df, dr}, t.spaces[{1, 6}].size(), all(2), false);
    assert(obstruction.steps.size() == 2 && variation.steps.size() == 2);
    auto sum = df;
    sparse_add(sum, dr, 1);
    cout << "SU(2) " << label << " (C.6-7) Q0 Q1 nonzero (forward, reverse, average) " << !df.empty()
         << " " << !dr.empty() << " " << !sum.empty() << ", residual span " << variation.steps.size()
         << ", obstruction span " << obstruction.steps.size() << "\n";
}
