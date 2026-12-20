// Independent witness reduction. Apply Q1 to the original trace polynomial
// with no choice of tree representative, then test membership in im Q0.
#include "letters.hpp"

using Poly = Letters::Poly;
struct Test {
    Theory &bf;
    Spaces spaces;
    Letters letters;
    int m, g;
    Factor source, target, image;

    Factor d0(int b, int c, const Factor &quotient, bool keep) {
        auto &from = spaces[{b, c}];
        auto &to = spaces[{b, c + 1}];
        auto domain = quotient.complement(from.size());
        Matrix columns(from.size());
        for (int j : domain)
            columns[j] = bf.tree_column(from, j, to, b, c);
        Factor result;
        result.eliminate(std::move(columns), to.size(), domain, keep);
        return result;
    }

    Sparse apply(const Sparse &in, int b, int c) {
        auto &from = spaces[{b, c}];
        auto &to = spaces[{b - 1, c + 1}];
        Sparse result;
        for (auto &[i, v] : in)
            sparse_add(result, bf.loop_column(from, i, to, b, c), v);
        return result;
    }

    Test(Theory &t, int charge, int b, int c) : bf(t), letters{t}, m(b), g(c) {
        Signature sig;
        Word w{};
        bf.enumerate(spaces, w, sig, charge, charge);
        source = d0(m, g - 1, {}, true);
        target = d0(m - 1, g, {}, true);
        auto prev = d0(m + 1, g - 2, {}, true);
        auto cycles = d0(m + 1, g - 1, prev, false).kernel();
        Matrix images;
        for (auto &v : cycles) {
            auto value = apply(v, m + 1, g - 1);
            source.reduce(value);
            images.push_back(std::move(value));
        }
        image.eliminate(std::move(images), spaces[{m, g}].size(), all(cycles.size()), true);
    }

    struct Witness {
        string name;
        Sparse value, variation;
    };

    Witness test(string label, Poly tree) {
        auto &from = spaces[{m, g}];
        auto &to = spaces[{m, g + 1}];
        auto vec = letters.coordinates(std::move(tree), from);
        Sparse d;
        for (auto &[i, v] : vec)
            sparse_add(d, bf.tree_column(from, i, to, m, g), v);
        assert(d.empty());
        auto output = apply(vec, m, g);
        target.reduce(output);
        source.reduce(vec);
        image.reduce(vec);
        return {label, std::move(vec), std::move(output)};
    }
};

#include "appendix.hpp"

Poly spin(const Theory &t, const Poly &p, bool raise) {
    Poly out{p.length, {}};
    for (auto &[w, v] : p.values)
        for (int i = 0; i < p.length; ++i) {
            auto [b, x, y] = t.species[w[i] / 8];
            int k = raise ? y : x;
            if (!k)
                continue;
            int shift = raise ? 1 : -1;
            Word z = w;
            z[i] = t.code(b, x + shift, y - shift) + Theory::colour(w[i]);
            out.add(z, k * v, t.ghost);
        }
    return out;
}

Poly singlet(const Theory &t, Poly p) {
    for (int j = 1; j <= 4; ++j) {
        auto image = spin(t, spin(t, p, true), false);
        for (auto &[w, v] : image.values)
            p.add(w, -v / (j * (j + 1)), t.ghost);
    }
    assert(spin(t, p, true).values.empty());
    return p;
}

void report(Test &t, const Test::Witness &w) {
    int src = t.source.steps.size() + t.image.steps.size(), dest = t.target.steps.size();
    cout << w.name << " source rank " << src << " -> " << src + int(!w.value.empty()) << ", target rank "
         << dest << " -> " << dest + int(!w.variation.empty()) << '\n';
}

int main() {
    Theory bf(2);
    Test t(bf, 6, 2, 4);
    auto &l = t.letters;
    auto printed = l.printed(6, 6, 2, 4);
    auto v = t.test("SU(2) M=12 Table 3", printed);
    auto a = t.test("SU(2) M=12 singlet projection", singlet(bf, printed));
    report(t, v);
    report(t, a);
    assert(!v.value.empty() && !v.variation.empty());
    assert(!a.value.empty() && !a.variation.empty());
    control(t, "Table 3", printed, 32);
    control(t, "singlet", singlet(bf, printed), Q(16, 3));
    auto A = l.trace({bf.code(1, 0, 0), bf.code(1, 0, 0)});
    auto C = l.C(0);
    auto D = [&](const Poly &p) { return l.derivative(l.derivative(p, 1), 2); };
    auto term = l.multiply(A, l.multiply(D(C), D(C)));
    auto other = l.multiply(D(A), l.multiply(C, D(C)));
    auto first = t.test("SU(2) first summand", term);
    auto second = t.test("SU(2) second summand", other);
    assert(!first.variation.empty() && !second.variation.empty());
    assert(first.variation.begin()->first == second.variation.begin()->first);
    Q ratio = -first.variation.begin()->second / second.variation.begin()->second;
    cout << "SU(2) coefficient from cancelling the first residual coordinate = " << ratio << "\n";
    assert(ratio == 2);
    for (auto &[w, u] : other.values)
        term.add(w, u * ratio, bf.ghost);
    auto completed = t.test("SU(2) combined", term);
    report(t, completed);
    assert(completed.variation.empty() && !completed.value.empty());

    Theory b3(3);
    Test t3(b3, 4, 3, 2);
    Test t4(b3, 4, 2, 4);
    auto &r = t3.letters;
    auto c3 = t3.test("SU(3) C3", r.C(3));
    auto c11 = t4.test("SU(3) C1^2", r.multiply(r.C(1), r.C(1)));
    auto c20 = t4.test("SU(3) C2 C0", r.multiply(r.C(2), r.C(0)));
    report(t3, c3);
    report(t4, c11);
    report(t4, c20);
    for (auto w : {c3, c11, c20})
        assert(w.variation.empty() && !w.value.empty());
    Q k = c20.value.begin()->second / c11.value.begin()->second;
    sparse_add(c20.value, c11.value, -k);
    assert(k == -2 && c20.value.empty());
    cout << "SU(3) [C2 C0] = " << k << " [C1^2]\n";
}
