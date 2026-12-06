// Finite-field tensor quadrature of a square multiaffine map's signed Jacobian.
// Input and output use canonical residues. Each OpenMP thread reads the same grid.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Residue = std::uint16_t;
constexpr int max_dimension = 15;

struct Field {
    unsigned p;
    std::uint64_t reciprocal;
    std::vector<Residue> inverse;

    explicit Field(unsigned prime) : p(prime), reciprocal((1ULL << 32) / p), inverse(p) {
        if (p < 5 || p > 65521) throw std::runtime_error("Unsupported prime");
        inverse[1] = 1;
        for (unsigned k = 2; k < p; ++k)
            inverse[k] = p - (p / k) * static_cast<unsigned>(inverse[p % k]) % p;
    }
    unsigned reduce(std::uint32_t x) const {
        unsigned quotient = (x * reciprocal) >> 32;
        unsigned r = x - quotient * p;
        return r >= p ? r - p : r;
    }
    unsigned difference(unsigned x, unsigned y) const { return x >= y ? x-y : x+p-y; }
    unsigned product(unsigned x, unsigned y) const { return reduce(x*y); }

    unsigned determinant(Residue a[max_dimension][max_dimension], int d) const {
        unsigned result = 1;
        for (int j = 0; j < d; ++j) {
            if (!a[j][j]) {
                int i = j+1;
                while (i < d && !a[i][j]) ++i;
                if (i == d) return 0;
                for (int k = j; k < d; ++k) std::swap(a[i][k], a[j][k]);
                result = p - result;
            }
            result = product(result, a[j][j]);
            unsigned inv = inverse[a[j][j]];
            for (int i = j+1; i < d; ++i) {
                if (!a[i][j]) continue;
                unsigned scale = product(a[i][j], inv);
                for (int k = j+1; k < d; ++k)
                    a[i][k] = difference(a[i][k], product(scale, a[j][k]));
            }
        }
        return result;
    }
};

int main() {
    int d, prime, moments, threads;
    if (!(std::cin >> d >> prime >> moments >> threads) || d < 1 || d > max_dimension ||
        prime < 5 || prime > 65521 || threads < 1 || (moments != 0 && moments != 1)) return 2;
    Field field(prime);
    std::vector<std::vector<unsigned>> nodes(d), weights(d);
    std::vector<std::size_t> stride(d);
    std::size_t count = 1;
    unsigned denominator = 1;
    for (int j = 0; j < d; ++j) {
        unsigned size;
        std::cin >> size;
        if (size < 2 || size > 8) return 2;
        stride[j] = count;
        count *= size;
        if (count * d * sizeof(Residue) > 768ULL * 1024 * 1024) {
            std::cerr << "Tensor grid exceeds 768 MiB workspace\n";
            return 2;
        }
        nodes[j].resize(size);
        weights[j].resize(size);
        for (auto &v : nodes[j]) { std::cin >> v; if (v >= field.p) return 2; }
        for (auto &v : weights[j]) { std::cin >> v; if (v >= field.p) return 2; }
        denominator = field.product(denominator, field.difference(nodes[j][1], nodes[j][0]));
    }
    if (!denominator) return 2;
    std::size_t corners = 1U << d;
    std::vector<Residue> grid(count*d);
    for (int i = 0; i < d; ++i) {
        int terms;
        std::cin >> terms;
        if (terms < 0 || static_cast<std::size_t>(terms) > corners) return 2;
        for (int m = 0; m < terms; ++m) {
            unsigned mask, val;
            if (!(std::cin >> mask >> val) || mask >= corners || val >= field.p) return 2;
            grid[mask*d+i] = val;
        }
    }
    // Binary subset sums evaluate the monomial coefficients at every cube corner.
    for (int j = 0; j < d; ++j) {
        for (std::size_t m = 0; m < corners; ++m) {
            if (!(m & (1U << j))) continue;
            for (int i = 0; i < d; ++i) {
                unsigned v = grid[m*d+i] + grid[(m^(1U << j))*d+i];
                grid[m*d+i] = v >= field.p ? v-field.p : v;
            }
        }
    }
    std::size_t used = corners*d;
    for (int j = 0; j < d; ++j) {
        std::size_t width = stride[j]*d;
        std::size_t blocks = used / (2*width);
        // Expanding high blocks first preserves the inputs to every lower block.
        for (std::size_t block = blocks; block-- > 0;) {
            for (std::size_t i = 0; i < width; ++i) {
                unsigned left = grid[2*block*width+i];
                unsigned diff = field.difference(grid[(2*block+1)*width+i], left);
                for (unsigned k = 0; k < nodes[j].size(); ++k)
                    grid[(block*nodes[j].size()+k)*width+i] = field.reduce(left + nodes[j][k]*diff);
            }
        }
        used = blocks * nodes[j].size() * width;
    }
    std::array<std::uint64_t, max_dimension+1> sum{};
    #pragma omp parallel num_threads(threads)
    {
        std::array<std::uint64_t, max_dimension+1> local{};
        #pragma omp for schedule(static)
        for (std::int64_t index = 0; index < static_cast<std::int64_t>(count); ++index) {
            Residue matrix[max_dimension][max_dimension];
            unsigned weight = 1;
            for (int j = 0; j < d; ++j) {
                unsigned k = (index / stride[j]) % nodes[j].size();
                weight = field.product(weight, weights[j][k]);
                std::size_t base = index - k*stride[j];
                auto lo = &grid[base*d], hi = &grid[(base+stride[j])*d];
                for (int i = 0; i < d; ++i) matrix[j][i] = field.difference(hi[i], lo[i]);
            }
            unsigned term = field.product(weight, field.determinant(matrix, d));
            local[0] += term;
            if (moments) for (int i = 0; i < d; ++i)
                local[i+1] += field.product(term, grid[index*d+i]);
        }
        #pragma omp critical
        for (int i = 0; i <= moments*d; ++i) sum[i] += local[i];
    }
    for (int i = 0; i <= moments*d; ++i)
        std::cout << field.product(sum[i] % field.p, field.inverse[denominator]) << ' ';
    std::cout << '\n';
}
