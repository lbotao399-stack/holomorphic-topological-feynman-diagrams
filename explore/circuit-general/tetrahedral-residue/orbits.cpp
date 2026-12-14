// Coefficients of powers of a five-point symmetric determinant.
// Each coefficient is accumulated over its full S5 orbit, including zeros.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <vector>
#include <gmpxx.h>

using EdgeList = std::array<unsigned char, 10>;
using Permutation = std::array<int, 5>;
using Table = std::map<EdgeList, mpz_class>;

class FivePoints {
    int edge[5][5]{};
    std::vector<EdgeList> permutations;
    std::map<EdgeList, int> terms;

    EdgeList largest(const EdgeList& x) const {
        EdgeList best = x;
        for (const auto& p : permutations) {
            for (int i = 0; i < 10; ++i) {
                if (x[p[i]] < best[i]) break;
                if (x[p[i]] > best[i]) {
                    for (; i < 10; ++i) best[i] = x[p[i]];
                    break;
                }
            }
        }
        return best;
    }

    int stabilizer(const EdgeList& x) const {
        int count = 0;
        for (const auto& p : permutations) {
            int i = 0;
            while (i < 10 && x[i] == x[p[i]]) ++i;
            if (i == 10) ++count;
        }
        return count;
    }

public:
    FivePoints() {
        int k = 0;
        for (int i = 0; i < 5; ++i)
            for (int j = i+1; j < 5; ++j)
                edge[i][j] = edge[j][i] = k++;
        Permutation p{0,1,2,3,4};
        do {
            EdgeList action{}, monomial{};
            int sign = 1;
            for (int i = 0; i < 5; ++i) {
                for (int j = i+1; j < 5; ++j) {
                    action[edge[i][j]] = edge[p[i]][p[j]];
                    if (p[i] > p[j]) sign = -sign;
                }
                if (i == p[i]) sign = 0;
                else ++monomial[edge[i][p[i]]];
            }
            permutations.push_back(action);
            if (sign) terms[monomial] += sign;
        } while (std::next_permutation(p.begin(), p.end()));
        assert(terms.size() == 22 && permutations.size() == 120);
        for (auto& [m, c] : terms) {
            assert(c == 2 || c == -2);
            c /= 2;
        }
    }

    Table multiply(const Table& current) const {
        Table result;
        for (const auto& [x, value] : current)
            for (const auto& [y, sign] : terms) {
                EdgeList z{};
                for (int j = 0; j < 10; ++j) z[j] = x[j] + y[j];
                result[largest(z)] += sign * value;
            }
        return result;
    }

    void emit(int n, const Table& current) const {
        size_t labelled = 0, count = 0;
        mpz_class total = 0, squares = 0;
        std::vector<EdgeList> zeros;
        for (const auto& [x, value] : current) {
            total += value;
            if (x[0] > n) continue;
            const int orbit = 120 / stabilizer(x);
            assert(value % orbit == 0);
            labelled += orbit;
            ++count;
            squares += (value / orbit) * value;
            if (value == 0) zeros.push_back(x);
        }
        assert(total == (mpz_class(1) << n));
        std::cout << n << " " << current.size() << " " << count << " "
                  << labelled << " " << squares << " " << zeros.size();
        for (const auto& x : zeros)
            for (auto a : x) std::cout << " " << int(a);
        std::cout << std::endl;
    }
};

int main() {
    FivePoints points;
    Table current{{EdgeList{}, 1}};
    points.emit(0, current);
    for (int n = 1; n <= 38; ++n) {
        current = points.multiply(current);
        points.emit(n, current);
    }
}
