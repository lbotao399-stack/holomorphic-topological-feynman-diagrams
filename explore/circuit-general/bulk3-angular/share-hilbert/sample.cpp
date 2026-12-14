// Integral share coefficients by interpolation of the compressed current determinant.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using U = std::uint32_t;
using Wide = std::uint64_t;
template <int N> using Matrix = std::array<std::array<U, 2 * N - 4>, N>;

template <U p> struct Field {
    static U norm(int a) { return a < 0 ? p - U(-a) : U(a); }
    static U add(U a, U b) {
        U s = a + b;
        return s >= p ? s - p : s;
    }
    static U sub(U a, U b) { return a < b ? a + p - b : a - b; }
    static U mul(U a, U b) { return Wide(a) * b % p; }
    static U inv(U a) {
        if (!a)
            throw std::runtime_error("Singular");
        U x = 1;
        for (U e = p - 2; e; e >>= 1, a = mul(a, a))
            if (e & 1)
                x = mul(x, a);
        return x;
    }
    static U value(U a, U b, int s) {
        switch (s) {
        case 0:
            return sub(a, add(b, b));
        case 1:
            return sub(a, b);
        case 2:
            return a;
        case 3:
            return add(a, b);
        default:
            return add(a, add(b, b));
        }
    }
    template <int N> static U eliminate(Matrix<N> &m) {
        // First four columns. All remaining blocks are affine coefficient pairs.
        U d = 1;
        for (int k = 0; k < 4; ++k) {
            int r = k;
            while (r < N && !m[r][k])
                ++r;
            if (r == N)
                return 0;
            if (r != k) {
                std::swap(m[k], m[r]);
                d = p - d;
            }
            d = mul(d, m[k][k]);
            U invp = inv(m[k][k]);
            for (int i = k + 1; i < N; ++i)
                if (m[i][k]) {
                    U f = mul(m[i][k], invp);
                    for (int j = k + 1; j < 2 * N - 4; j++)
                        m[i][j] = sub(m[i][j], mul(f, m[k][j]));
                }
        }
        return d;
    }
    // Laplace expansion in the first two rows.
    static U det4(U m[4][4]) {
        auto a = [&](int i, int j, int k) {
            return sub(mul(m[k][i], m[k + 1][j]), mul(m[k][j], m[k + 1][i]));
        };
        U d = 0;
        for (int i = 1; i < 4; i++) {
            int j = 1 + i % 3, k = 1 + (i + 1) % 3;
            d = add(d, mul(a(0, i, 0), a(j, k, 2)));
            d = add(d, mul(a(0, i, 2), a(j, k, 0)));
        }
        return d;
    }

    int c[5][12], f[8][12], h[4][3], w[3][12][4];

    void read() {
        for (auto &r : c)
            for (auto &a : r)
                std::cin >> a;
        for (auto &r : f)
            for (auto &a : r)
                std::cin >> a;
        for (auto &r : h)
            for (auto &a : r)
                std::cin >> a;
        // Eliminate the first three unit share rows, leaving twelve rows.
        // Each pin clears one of the five cycle coordinates in its block.
        for (auto &r : c)
            for (auto a : r)
                if (a < -1 || a > 1)
                    throw std::runtime_error("Cycle entry");
        for (auto &r : f)
            for (auto a : r)
                if (a < -1 || a > 1)
                    throw std::runtime_error("Tree flow entry");
        for (auto &r : h)
            if (r[0] < 0 || r[0] >= 12 || r[1] < 0 || r[1] >= 8 || r[2] < 0 || r[2] >= 8)
                throw std::runtime_error("Pin entry");
        for (int j = 0; j < 3; j++) {
            int e = h[j][0], q = 0;
            while (q < 5 && !c[q][e])
                ++q;
            if (q == 5)
                throw std::runtime_error("Empty pin column");
            for (int i = 0; i < 12; i++) {
                int a = 0;
                for (int b = 0; b < 5; b++)
                    if (b != q)
                        w[j][i][a++] = c[b][i] - c[q][i] * c[b][e] * c[q][e];
            }
        }
    }
    void response(const int lengths[12], U y[8][12]) {
        U m[5][13];
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 13; j++) {
                int z = 0;
                for (int e = 0; e < 12; e++)
                    z += c[i][e] * lengths[e] * (j < 5 ? c[j][e] : f[j - 5][e]);
                m[i][j] = norm(z);
            }
        for (int j = 0; j < 5; j++) {
            int r = j;
            while (r < 5 && !m[r][j])
                ++r;
            if (r == 5)
                throw std::runtime_error("Cycle basis");
            std::swap(m[j], m[r]);
            U d = inv(m[j][j]);
            for (int k = j; k < 13; k++)
                m[j][k] = mul(m[j][k], d);
            for (int i = 0; i < 5; i++)
                if (i != j) {
                    U a = m[i][j];
                    for (int k = j; k < 13; k++)
                        m[i][k] = sub(m[i][k], mul(a, m[j][k]));
                }
        }
        for (int j = 0; j < 8; j++)
            for (int e = 0; e < 12; e++) {
                U a = norm(f[j][e]);
                for (int k = 0; k < 5; k++) {
                    if (c[k][e] > 0)
                        a = sub(a, m[k][5 + j]);
                    if (c[k][e] < 0)
                        a = add(a, m[k][5 + j]);
                }
                y[j][e] = a;
            }
    }
    static void interpolate(U out[625]) {
        // Power coefficients from values at -2,-1,0,1,2. Divide by 24.
        const int V[5][5] = {{0, 0, 24, 0, 0},
                             {2, -16, 0, 16, -2},
                             {-1, 16, -30, 16, -1},
                             {-2, 4, 0, -4, 2},
                             {1, -4, 6, -4, 1}};
        U d = inv(24), T[5][5];
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 5; j++)
                T[i][j] = mul(d, norm(V[i][j]));
        for (int step = 1; step < 625; step *= 5)
            for (int off = 0; off < 625; off += step * 5)
                for (int start = off; start < off + step; start++) {
                    U t[5] = {};
                    for (int i = 0; i < 5; i++)
                        for (int j = 0; j < 5; j++)
                            t[i] = add(t[i], mul(T[i][j], out[start + j * step]));
                    for (int i = 0; i < 5; i++)
                        out[start + i * step] = t[i];
                }
    }

    void row(const int lengths[12], U out[625]) {
        U y[8][12];
        response(lengths, y);
        std::fill(out, out + 625, 0);
        // Fix the fourth share. Each four-column block is affine in
        // the corresponding source share. Eliminate in that order.
        for (int d = 0; d < 5; d++) {
            U m[3][12][2][4];
            for (int i = 0; i < 12; i++) {
                int e = i ? i - 1 : h[3][0];
                U x = y[h[3][1]][e], z = y[h[3][2]][e];
                U sink = value(x, sub(z, x), d);
                for (int j = 0; j < 3; j++) {
                    U a = y[h[j][1]][e], b = y[h[j][2]][e];
                    U t = i ? sub(a, sink) : p - 1, r = i ? sub(b, a) : 0;
                    for (int k = 0; k < 4; k++) {
                        U v = norm(w[j][e][k]);
                        m[j][i][0][k] = mul(v, t);
                        m[j][i][1][k] = mul(v, r);
                    }
                }
            }
            for (int a = 0; a < 5; a++) {
                Matrix<12> A;
                for (int i = 0; i < 12; i++)
                    for (int j = 0; j < 4; j++) {
                        A[i][j] = value(m[0][i][0][j], m[0][i][1][j], a);
                        for (int k = 0; k < 4; k++)
                            A[i][4 + 4 * k + j] = m[1 + k / 2][i][k % 2][j];
                    }
                U x = eliminate<12>(A);
                if (!x)
                    continue;
                for (int b = 0; b < 5; b++) {
                    Matrix<8> B;
                    for (int i = 0; i < 8; i++) {
                        for (int j = 0; j < 4; j++)
                            B[i][j] = value(A[i + 4][j + 4], A[i + 4][j + 8], b);
                        for (int j = 0; j < 8; j++)
                            B[i][j + 4] = A[i + 4][j + 12];
                    }
                    U r = mul(x, eliminate<8>(B));
                    if (!r)
                        continue;
                    for (int c = 0; c < 5; c++) {
                        U C[4][4];
                        for (int i = 0; i < 4; i++)
                            for (int j = 0; j < 4; j++)
                                C[i][j] = value(B[i + 4][j + 4], B[i + 4][j + 8], c);
                        out[a + 5 * (b + 5 * (c + 5 * d))] = mul(r, det4(C));
                    }
                }
            }
        }
        interpolate(out);
    }
};

template <U p> void execute() {
    Field<p> calculator;
    calculator.read();
    int count;
    std::cin >> count;
    for (int i = 0; i < count; i++) {
        int lengths[12];
        for (auto &v : lengths) {
            std::cin >> v;
            if (v < 1 || v > 5)
                throw std::runtime_error("Length out of range");
        }
        if (!std::cin)
            throw std::runtime_error("Invalid input");
        U out[625];
        calculator.row(lengths, out);
        std::cout.write(reinterpret_cast<const char *>(out), sizeof(out));
    }
}

int main() {
    int idx;
    std::cin >> idx;
    switch (idx) {
    case 0:
        execute<2147483647>();
        break;
    case 1:
        execute<2147483629>();
        break;
    case 2:
        execute<2147483587>();
        break;
    case 3:
        execute<2147483579>();
        break;
    case 4:
        execute<2147483563>();
        break;
    case 5:
        execute<2147483549>();
        break;
    default:
        return 1;
    }
}
