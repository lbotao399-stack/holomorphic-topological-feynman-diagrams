// Conserving wave ranks for scalar divergence-free jets in dimension three.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
static constexpr int p = 17;
#ifdef SCALAR_THIRTY
static constexpr int factors = 11;
static constexpr int seed = 306901, five = 148, six = 9244;
#else
static constexpr int factors = 7;
static constexpr int seed = 186901, five = 53, six = 1233;
#endif
using V = array<int, 3>;
static int mod(int x) {
  x %= p;
  return x < 0 ? x + p : x;
}
static V combine(V a, int s, V b, int t) {
  V c;
  for (int i = 0; i < 3; i++)
    c[i] = mod(s * a[i] + t * b[i]);
  return c;
}
static int dot(V a, V b) {
  return mod(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
}
static V cross(V a, V b) {
  V c;
  for (int i = 0; i < 3; i++)
    c[i] =
        mod(a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]);
  return c;
}
using Byte = uint8_t;
struct Logs {
  array<Byte, 17> log{};
  array<Byte, 16> power{};
  Logs() {
    int v = 1;
    log[0] = 255;
    for (int i = 0; i < 16; i++) {
      log[v] = i;
      power[i] = v;
      v = v * 3 % p;
    }
    for (int i = 1; i < p; i++)
      assert(power[log[i]] == i);
  }
};
const Logs tab;
struct Wave {
  V q, u;
};
struct Symbol {
  int h;
  array<int, 6> graph{};
  array<array<int, 3>, factors> triangles{};
  Symbol(int size, mt19937 &rng, bool varied) : h(size) {
    // Repeated low momentum degrees occur rarely under uniform sampling.
    // Preassign some of the first labels to test these columns as well.
    int low = varied ? rng() % 4 : 0;
    while (true) {
      array<int, 6> degree{};
      for (int i = 0; i < h; i++) {
        int k = graph[i] = (i + 1 + rng() % (h - 1)) % h;
        degree[k]++;
      }
      array<int, factors> filled{};
      for (int i = 0; i < low; i++) {
        int count = 2 + int(rng() % 3);
        while (degree[i] < count) {
          int j = rng() % factors;
          auto &t = triangles[j];
          auto end = t.begin() + filled[j];
          if (filled[j] == 3 || find(t.begin(), end, i) != end)
            continue;
          t[filled[j]++] = i;
          degree[i]++;
        }
      }
      for (int j = 0; j < factors; j++) {
        auto &t = triangles[j];
        do {
          for (int k = filled[j]; k < 3; k++)
            t[k] = low + rng() % (h - low);
        } while (t[0] == t[1] || t[0] == t[2] || t[2] == t[1]);
        for (int k = filled[j]; k < 3; k++)
          degree[t[k]]++;
      }
      if (*min_element(degree.begin(), degree.begin() + h) >= 2)
        break;
    }
  }
};
struct ColumnSpace {
  int dim, rank = 0;
  vector<vector<Byte>> pivots;
  explicit ColumnSpace(int d) : dim(d), pivots(d) {}
  bool add(const vector<int> &input) {
    vector<int> work(input);
    for (int i = 0; i < dim; i++) {
      int v = work[i] % p;
      if (!v)
        continue;
      if (pivots[i].empty()) {
        int inv = tab.power[(16 - tab.log[v]) % 16];
        pivots[i].resize(dim);
        for (int j = i; j < dim; j++)
          pivots[i][j] = Byte((work[j] % p) * inv % p);
        rank++;
        return true;
      }
      v = p - v;
      auto *u = pivots[i].data();
      for (int j = i + 1; j < dim; j++)
        work[j] += v * u[j];
    }
    return false;
  }
};
static int triple(int i, int j, int k) { return 36 + i * 36 + j * 6 + k; }
struct Samples {
  int h, rows, fusions, d;
  vector<Byte> table;
  vector<Byte> sign;
  Samples(int size, int n, bool boundary, mt19937 &rng)
      : h(size), rows(n), fusions(boundary ? h * (h + 1) / 2 : 1),
        d(rows * fusions), table(252 * d), sign(d) {
    assert(rows % 16 == 0);
    for (int row = 0; row < rows; row++) {
      int inputs = h + int(boundary);
      vector<Wave> raw(inputs);
      V sum{};
      for (int i = 0; i < inputs; i++) {
        V a, b;
        for (int l = 0; l < 3; l++) {
          a[l] = rng() % p;
          b[l] = rng() % p;
        }
        if (i == inputs - 1)
          a = combine(sum, -1, sum, 0);
        sum = combine(sum, 1, a, 1);
        raw[i] = {a, cross(a, b)};
      }
      assert(sum == V{});
      if (factors == 11 && any_of(raw.begin(), raw.end(),
                                  [](const Wave &a) { return a.u == V{}; })) {
        row--;
        continue;
      }
      int step = 0;
      auto record = [&](const vector<Wave> &data, int s) {
        int k = step++ * rows + row;
        sign[k] = s ? 8 : 0;
        for (int i = 0; i < h; i++) {
          assert(dot(data[i].q, data[i].u) == 0);
          for (int j = 0; j < h; j++) {
            table[(i * 6 + j) * d + k] = tab.log[dot(data[i].q, data[j].u)];
            V x = cross(data[i].q, data[j].q);
            for (int l = 0; l < h; l++)
              table[triple(i, j, l) * d + k] = tab.log[dot(x, data[l].q)];
          }
        }
      };
      if (!boundary)
        record(raw, 0);
      else
        for (int i = 0; i < inputs; i++)
          for (int j = i + 1; j < inputs; j++) {
            auto [q, u] = raw[i];
            auto [r, v] = raw[j];
            vector<Wave> fused{
                {combine(q, 1, r, 1), combine(v, dot(r, u), u, -dot(q, v))}};
            for (int k = 0; k < inputs; k++)
              if (k != i && k != j)
                fused.push_back(raw[k]);
            record(fused, (i + j) % 2);
          }
      assert(step == fusions);
    }
  }
  vector<int> evaluate(const Symbol &col) const {
    vector<uint16_t> sums(d);
    array<int, 6> q{0, 1, 2, 3, 4, 5};
    do {
      const Byte *t[6 + factors];
      int parity = 0;
      for (int i = 0; i < h; i++) {
        for (int j = 0; j < i; j++)
          parity ^= q[j] > q[i];
        t[i] = table.data() + (q[col.graph[i]] * 6 + q[i]) * d;
      }
      for (int i = 0; i < factors; i++) {
        auto [a, b, c] = col.triangles[i];
        t[i + h] = table.data() + triple(q[a], q[b], q[c]) * d;
      }
      // Each field value is a log base 3, with 255 denoting zero.
      // At most 17 factors and two signs. Reduce after ten factors.
#if defined(__ARM_NEON)
      const auto powers = vld1q_u8(tab.power.data());
      for (int k = 0; k < d; k += 16) {
        auto z = vaddq_u8(vdupq_n_u8(8 * parity), vld1q_u8(sign.data() + k));
        for (int i = 0; i < 10; i++)
          z = vqaddq_u8(z, vld1q_u8(t[i] + k));
        auto reduce = vbslq_u8(vceqq_u8(z, vdupq_n_u8(255)), z,
                               vandq_u8(z, vdupq_n_u8(15)));
        z = reduce;
        for (int i = 10; i < h + factors; i++)
          z = vqaddq_u8(z, vld1q_u8(t[i] + k));
        auto v = vqtbl1q_u8(powers, vandq_u8(z, vdupq_n_u8(15)));
        v = vbicq_u8(v, vceqq_u8(z, vdupq_n_u8(255)));
        vst1q_u16(sums.data() + k,
                  vaddw_u8(vld1q_u16(sums.data() + k), vget_low_u8(v)));
        vst1q_u16(sums.data() + k + 8,
                  vaddw_high_u8(vld1q_u16(sums.data() + k + 8), v));
      }
#else
      for (int k = 0; k < d; k++) {
        int z = 8 * parity + sign[k];
        for (int i = 0; i < h + factors; i++) {
          z += t[i][k];
          if (i == 9 && z < 255)
            z %= 16;
        }
        if (z < 255)
          sums[k] += tab.power[z % 16];
      }
#endif
    } while (next_permutation(q.begin(), q.begin() + h));
    vector<int> result(rows);
    for (int k = 0; k < d; k++)
      result[k % rows] += sums[k];
    return result;
  }
};
int main() {
  mt19937 rng(seed);
  for (int h : {4, 5, 6}) {
    const int dim = h == 4 ? 1 : h == 5 ? five : six;
    const int n = (dim / 16 + 2) * 16;
    const int goal = h == 4 ? 1 : h == 5 ? five - 1 : six - five + 1;
    Samples plain(h, n, false, rng);
    Samples fused(h, n, true, rng);
    ColumnSpace source(n), target(n);
    int draws = 0;
    for (; draws < dim * 15 &&
           (h < 6 ? source.rank < dim : target.rank < goal);) {
      Symbol col(h, rng, factors == 11 && h == 6 && draws >= 6200);
      draws++;
#ifdef SHOW_STEPS
      if (draws % 500 == 0)
        cerr << h << " draws " << draws << " retained " << source.rank
             << " target " << target.rank << endl;
#endif
      if (!source.add(plain.evaluate(col)))
        continue;
      target.add(fused.evaluate(col));
    }
    cout << "prime " << p << " inputs " << h << " draws " << draws << " tests "
         << n << " filtered columns " << source.rank << " outgoing rank "
         << target.rank << endl;
    assert(source.rank <= dim && target.rank == goal);
  }
}
