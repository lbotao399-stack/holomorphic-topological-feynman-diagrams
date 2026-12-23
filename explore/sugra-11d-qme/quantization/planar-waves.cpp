// Conserving wave ranks for two-dimensional formal Hamiltonian vector fields.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
#ifdef PLANAR_LARGE_FIELD
static constexpr int p = 61, generator = 2;
#else
static constexpr int p = 31, generator = 3;
#endif
static constexpr int order = p - 1;
using V = array<int, 2>;
static int mod(int x) {
  x %= p;
  return x < 0 ? x + p : x;
}
static V combine(V a, int s, V b, int t) {
  V c;
  for (int i = 0; i < 2; i++)
    c[i] = mod(s * a[i] + t * b[i]);
  return c;
}
static int bracket(V a, V b) { return mod(a[0] * b[1] - a[1] * b[0]); }
using Byte = uint8_t;
// Nonzero residues are powers of generator. The sentinel 255 denotes zero.
struct Logs {
  array<Byte, p> log{};
  array<Byte, p == 31 ? 32 : 64> power{};
  Logs() {
    int v = 1;
    log[0] = 255;
    for (int i = 0; i < order; i++) {
      log[v] = i;
      power[i] = v;
      v = v * generator % p;
    }
    for (int i = 1; i < p; i++)
      assert(power[log[i]] == i);
  }
};
const Logs tab;

// A product of total determinants, with every input of degree at least 3.
struct Symbol {
  vector<array<int, 3>> edge;
  Symbol(int h, int total, mt19937 &rng) {
    while (true) {
      vector<int> d(h, 3);
      int extra = total * 2 - 3 * h;
      for (int i = 0; i < extra;) {
        int m = std::min(1 + int(rng() % 5), extra - i);
        d[rng() % h] += m;
        i += m;
      }
      if (*max_element(d.begin(), d.end()) > total)
        continue;
      int rem = 2 * total;
      vector<int> open;
      int mult[7][7]{};
      for (int i = 0; i < h; i++) {
        int v = d[i], a = open.size();
        rem -= v;
        int low = max(0, (v + a - rem) / 2), high = min(v, a);
        if (low > high)
          break;
        int pair = low + rng() % (high - low + 1);
        for (int j = 0; j < pair; j++) {
          int k = rng() % open.size();
          mult[open[k]][i]++;
          open[k] = open.back();
          open.pop_back();
        }
        for (int j = pair; j < v; j++)
          open.push_back(i);
      }
      if (rem || !open.empty())
        continue;
      edge.clear();
      int sum = 0;
      for (int i = 0; i < h; i++)
        for (int j = i + 1; j < h; j++)
          if (mult[i][j]) {
            edge.push_back({i, j, mult[i][j]});
            sum += mult[i][j];
          }
      if (sum == total && edge.size() <= 15)
        return;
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
        int inv = tab.power[(order - tab.log[v]) % order];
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

static int index_of(int i, int j, int m) {
  return ((i * 7 + j) * order + (m % order));
}
// Alternating determinant symbols on conserving waves, optionally after fusion.
struct Samples {
  int h, rows, fusions, d;
  vector<Byte> table;
  vector<Byte> sign;
  Samples(int h, int n, bool boundary, mt19937 &rng)
      : h(h), rows(n), fusions(boundary ? h * (h + 1) / 2 : 1),
        d(rows * fusions), table(int64_t(7) * 7 * order * d), sign(d) {
    for (int row = 0; row < rows; row++) {
      int inputs = h + int(boundary);
      vector<V> raw(inputs);
      V sum{};
      for (int i = 0; i < inputs; i++) {
        V a{int(rng() % p), int(rng() % p)};
        if (i == inputs - 1)
          a = combine(sum, -1, sum, 0);
        sum = combine(sum, 1, a, 1);
        raw[i] = a;
      }
      assert(sum == V{});
#ifdef PLANAR_LARGE_FIELD
      // An alternating differentiated symbol vanishes on either configuration.
      auto sorted = raw;
      sort(sorted.begin(), sorted.end());
      if (sorted.front() == V{} ||
          adjacent_find(sorted.begin(), sorted.end()) != sorted.end()) {
        --row;
        continue;
      }
#endif
      int step = 0;
      auto record = [&](vector<V> const &data, int s) {
        int k = step++ * rows + row;
        sign[k] = tab.log[mod(s)];
        for (int i = 0; i < h; i++)
          for (int j = 0; j < h; j++) {
            int x = bracket(data[i], data[j]);
            for (int m = 1; m <= order; m++)
              table[int64_t(index_of(i, j, m)) * d + k] =
                  x ? (m * tab.log[x]) % order : 255;
          }
      };
      if (!boundary)
        record(raw, 1);
      else
        for (int i = 0; i < inputs; i++)
          for (int j = i + 1; j < inputs; j++) {
            vector<V> fused{combine(raw[i], 1, raw[j], 1)};
            for (int k = 0; k < inputs; k++)
              if (k != i && k != j)
                fused.push_back(raw[k]);
            record(fused, ((i + j) % 2 ? -1 : 1) * bracket(raw[i], raw[j]));
          }
      assert(step == fusions);
    }
  }
  vector<int> evaluate(Symbol const &col) const {
    vector<uint16_t> sums(d);
    array<int, 7> q{0, 1, 2, 3, 4, 5, 6};
    int zlen = col.edge.size();
    assert(d % 16 == 0 && 0 < zlen && zlen <= 15);
    do {
      const Byte *t[15];
      int parity = 0;
      for (int i = 0; i < h; i++)
        for (int j = 0; j < i; j++)
          parity ^= q[j] > q[i];
      for (int i = 0; i < zlen; i++) {
        auto [a, b, m] = col.edge[i];
        t[i] = table.data() + int64_t(index_of(q[a], q[b], m)) * d;
      }
#if defined(__ARM_NEON)
#ifdef PLANAR_LARGE_FIELD
      const auto powers = vld1q_u8_x4(tab.power.data());
#else
      const auto powers = vld1q_u8_x2(tab.power.data());
#endif
      for (int k = 0; k < d; k += 16) {
        auto add = [](uint8x16_t s, uint8x16_t t) {
          auto a = vqaddq_u8(s, t);
          auto r = vdupq_n_u8(order);
          auto mask = vbicq_u8(vcgeq_u8(a, r), vceqq_u8(a, vdupq_n_u8(255)));
          return vsubq_u8(a, vandq_u8(mask, r));
        };
        auto z =
            add(vdupq_n_u8((order / 2) * parity), vld1q_u8(sign.data() + k));
        for (int i = 0; i < zlen; i++)
          z = add(z, vld1q_u8(t[i] + k));
#ifdef PLANAR_LARGE_FIELD
        auto v = vqtbl4q_u8(powers, z);
#else
        auto v = vqtbl2q_u8(powers, z);
#endif
        vst1q_u16(sums.data() + k,
                  vaddw_u8(vld1q_u16(sums.data() + k), vget_low_u8(v)));
        vst1q_u16(sums.data() + k + 8,
                  vaddw_high_u8(vld1q_u16(sums.data() + k + 8), v));
      }
#else
      for (int k = 0; k < d; k++) {
        int z = sign[k] == 255 ? 255 : ((order / 2) * parity + sign[k]) % order;
        for (int i = 0; i < zlen; i++)
          z = z == 255 || t[i][k] == 255 ? 255 : (z + t[i][k]) % order;
        if (z < 255)
          sums[k] += tab.power[z % order];
      }
#endif
    } while (next_permutation(q.begin(), q.begin() + h));
    vector<int> result(rows);
    for (int k = 0; k < d; k++)
      result[k % rows] += sums[k];
    return result;
  }
};

int main(int argc, char **argv) {
  assert(argc == 6);
  int h = stoi(argv[1]), weight = stoi(argv[2]), dim = stoi(argv[3]),
      goal = stoi(argv[4]), seed = stoi(argv[5]);
  assert(3 <= h && h <= 6 && weight >= 2 && weight + 2 >= h &&
         weight <= 64 && weight % 2 == 0);
  assert(0 < goal && goal <= dim && dim <= 40000);
  mt19937 rng(seed);
  int n = (dim / 16 + 3) * 16;
  Samples plain(h, n, false, rng), fused(h, (goal / 16 + 5) * 16, true, rng);
  ColumnSpace source(n), target(fused.rows);
  int draws = 0;
  while (source.rank < dim && draws < dim * 20 && target.rank < goal) {
    ++draws;
    if (draws % 80 == 0)
      cerr << "weight " << weight << " draws " << draws << " pivots "
           << target.rank << endl;
    Symbol s(h, weight / 2 + h + 1, rng);
    if (!source.add(plain.evaluate(s)))
      continue;
    target.add(fused.evaluate(s));
  }
  if (target.rank != goal)
    cerr << "weight " << weight << " pivots " << target.rank << " goal " << goal
         << endl;
  assert(target.rank == goal);
  cout << "weight " << weight << " h " << h << " seed " << seed << " mod " << p
       << " attempts " << draws << " selected " << source.rank << " target "
       << target.rank << endl;
}
