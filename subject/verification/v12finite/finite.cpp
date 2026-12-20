#include "letters.hpp"

struct Page {
    int dim = 0, rank0 = 0, rank1 = 0;
    vector<int> free;
    Matrix reps, previous;
    Sparse candidate;
    int witness = 0;

    Sparse coordinates(Sparse vec, const Factor &boundaries) const {
        boundaries.reduce(vec);
        Sparse coeff;
        for (int i = 0; i < int(free.size()); ++i) {
            auto it = vec.find(free[i]);
            if (it != vec.end())
                coeff[i] = it->second;
        }
        for (auto &[i, v] : coeff)
            sparse_add(vec, reps[i], -v);
        if (!vec.empty())
            throw runtime_error("image did not land in tree cycles");
        return coeff;
    }
};

struct Record {
    int N, x, y, m, g, chain, r0, h0, r1, h1, witness;
};

bool vanishes(const Matrix &mat, const Sparse &vec) {
    Sparse total;
    for (auto &[i, v] : vec)
        sparse_add(total, mat.at(i), v);
    return total.empty();
}

vector<Record> sector(Theory &bf, int x, int y) {
    Spaces spaces;
    Signature sig;
    Word w{};
    bf.enumerate(spaces, w, sig, x, y);
    map<Grade, Page> pages;
    Letters letters{bf};
    for (int m = min(x, y); m >= 0; --m) {
        Factor boundaries;
        for (int g = 0; g <= x + y - 2 * m; ++g) {
            memory_check();
            auto &from = spaces[{m, g}];
            auto &to = spaces[{m, g + 1}];
            auto &prev = pages[{m + 1, g - 1}];
            auto &now = pages[{m, g}];
            now.dim = from.size();
            // Restrict to a coordinate complement of the incoming tree image.
            // The kernel on this complement supplies the tree classes.
            auto domain = boundaries.complement(from.size());
            Matrix tree(from.size());
            for (int j : domain)
                tree[j] = bf.tree_column(from, j, to, m, g);
            Factor outgoing;
            outgoing.eliminate(std::move(tree), to.size(), domain, true);
            now.rank0 = outgoing.steps.size();
            now.reps = outgoing.kernel();
            now.free = std::move(outgoing.free_cols);
            // Apply each required Q1 column just once to all tree representatives.
            auto &old = spaces[{m + 1, g - 1}];
            Matrix transposed(old.size()), incoming(prev.reps.size());
            for (int k = 0; k < int(prev.reps.size()); ++k)
                for (auto &[i, v] : prev.reps[k])
                    transposed[i].emplace(k, v);
            for (int j = 0; j < old.size(); ++j)
                if (!transposed[j].empty()) {
                    auto col = bf.loop_column(old, j, from, m + 1, g - 1);
                    for (auto &[k, v] : transposed[j])
                        sparse_add(incoming[k], col, v);
                }
            // Project to tree cohomology and reconstruct each Q1 image there.
            for (auto &vec : incoming)
                vec = now.coordinates(std::move(vec), boundaries);
            for (auto &vec : prev.previous)
                if (!vanishes(incoming, vec))
                    throw runtime_error("induced differential does not square to zero");
            if (!vanishes(incoming, prev.candidate))
                prev.witness = -1;
            now.previous = incoming;
            Factor transferred;
            transferred.eliminate(std::move(incoming), now.free.size(), all(prev.reps.size()), true);
            prev.rank1 = transferred.steps.size();
            prev.reps.clear();
            prev.previous.clear();
            auto printed = letters.printed(x, y, m, g);
            if (printed.length) {
                auto test = letters.coordinates(std::move(printed), from);
                now.candidate = now.coordinates(std::move(test), boundaries);
                auto reduced = now.candidate;
                transferred.reduce(reduced);
                now.witness = reduced.empty() ? -2 : 1;
            }
            boundaries = std::move(outgoing);
        }
    }
    vector<Record> result;
    for (auto &[grade, page] : pages)
        if (page.dim) {
            auto [m, g] = grade;
            int h0 = page.free.size(), h1 = h0 - page.rank1 - pages[{m + 1, g - 1}].rank1;
            assert((h0 == page.dim - page.rank0 - pages[{m, g - 1}].rank0 && h1 >= 0));
            result.push_back(
                {bf.G.N, x, y, m, g, page.dim, page.rank0, h0, page.rank1, h1, page.witness});
        }
    return result;
}

int main(int argc, char **argv) {
    if (argc != 4)
        return 1;
    int N = stoi(argv[1]), x = stoi(argv[2]), y = stoi(argv[3]);
    Theory bf(N);
    if (x < 0 || y < x || x + y > bf.bound)
        return 1;
    for (auto &a : sector(bf, x, y))
        cout << a.N << ' ' << a.x << ' ' << a.y << ' ' << a.m << ' ' << a.g << ' ' << a.chain << ' '
             << a.r0 << ' ' << a.h0 << ' ' << a.r1 << ' ' << a.h1 << ' ' << a.witness << '\n';
}
