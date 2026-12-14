// Shared histogram labels for the seven first-moment columns at q = 9.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <gmpxx.h>

using std::array;
using std::vector;
using Wide = unsigned __int128;
constexpr int Gamma[] = {0, 1, 1, 2, 6, 24, 120, 720, 5040};
constexpr unsigned labels = 1679616;  // 6^8
using Powers = array<int, 14>;
using Columns = array<mpz_class, 7>;

struct Join {
    int parallel, i, j;
};

struct Wheel {
    int n;
    vector<Join> joins;
    vector<int> order;

    // Return the canonical histogram, leaving a positive integral factor.
    unsigned evaluate(Powers row, const array<int, 5>& T, Wide& factor) const {
        factor = 1;
        for (int i : T) ++row[i];
        int next = 10;
        for (auto [parallel, i, j] : joins) {
            int a = row[i], b = row[j];
            if (parallel) { a = 9-a; b = 9-b; }
            assert(a > 0 && b > 0 && a+b <= 8);
            factor *= Gamma[a]*Gamma[b]*(5040/Gamma[a+b]);
            row[next++] = parallel ? 9-a-b : a+b;
        }

        int c = 0, total = 0, lo = 99, hi = -99;
        int previous = row[order[2*n-1]];
        array<int, 5> begin{}, end{};
        for (int i = 0; i < n; ++i) {
            const int s = row[order[i]], r = row[order[n+i]];
            assert(s >= 1 && s <= 8 && r >= 1 && r <= 8);
            factor *= Gamma[9-s]*Gamma[r];
            total += r;
            c += 2*s + previous + r - 18;
            previous = r;
            begin[i] = c-r+1;
            end[i] = c+r-1;
            lo = std::min(lo, begin[i]);
            hi = std::max(hi, end[i]);
        }
        assert(total > 9 && c == 0 && hi-lo <= 14);
        // Each interval contributes a contiguous run of digits equal to one.
        constexpr int ones[] = {0, 1, 7, 43, 259, 1555, 9331, 55987, 335923};
        int code = 0, reverse = 0;
        for (int i = 0; i < n; ++i) {
            assert((begin[i]-lo)%2 == 0);
            code += ones[(end[i]-lo)/2+1] - ones[(begin[i]-lo)/2];
            reverse += ones[(hi-begin[i])/2+1] - ones[(hi-end[i])/2];
        }
        return std::min(code,reverse);
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int rows, trees;
    Wheel wheel;
    std::cin >> wheel.n >> rows >> trees;
    assert(std::cin && 3 <= wheel.n && wheel.n <= 5 && rows>0 && trees>0);
    wheel.joins.resize(10-2*wheel.n);
    wheel.order.resize(2*wheel.n);
    int pos = 10;
    for (auto& j : wheel.joins) {
        std::cin >> j.parallel >> j.i >> j.j;
        assert(j.i>=0 && j.i<pos && j.j>=0 && j.j<pos);
        ++pos;
    }
    for (auto& i : wheel.order) {
        std::cin >> i;
        assert(i>=0 && i<pos);
    }
    vector<array<int,5>> cotrees(trees);
    for (auto& T : cotrees)
        for (auto& i : T) {
            std::cin >> i;
            assert(i>=0 && i<10);
        }
    vector<Powers> powers(rows);
    vector<Columns> coeff(rows);
    for (int j=0; j<rows; ++j) {
        for (int i=0; i<10; ++i) std::cin >> powers[j][i];
        for (auto& x : coeff[j]) std::cin >> x;
    }
    assert(std::cin);

    vector<int> ids(labels,-1);
    Wide factor;
    for (const auto& T : cotrees)
        for (const auto& p : powers)
            ids[wheel.evaluate(p,T,factor)] = 0;
    int count = 0;
    for (int& id : ids) if (id==0) id = count++;
    std::cout << count << '\n';
    for (unsigned i=0; i<labels; ++i) if (ids[i]>=0) std::cout << i << ' ';
    std::cout << std::endl;

    vector<mpz_class> packed(count);
    for (auto& v : packed) std::cin >> v;
    assert(std::cin);
    mpz_class scalar, product;
    for (const auto& T : cotrees) {
        Columns result{};
        for (int j=0; j<rows; ++j) {
            int id = ids[wheel.evaluate(powers[j],T,factor)];
            assert(id>=0);
            mpz_import(scalar.get_mpz_t(),1,1,sizeof(factor),0,0,&factor);
            mpz_mul(product.get_mpz_t(),scalar.get_mpz_t(),packed[id].get_mpz_t());
            for (int k=0; k<7; ++k)
                mpz_addmul(result[k].get_mpz_t(), product.get_mpz_t(), coeff[j][k].get_mpz_t());
        }
        for (const auto& x : result) std::cout << x << '\n';
    }
}
