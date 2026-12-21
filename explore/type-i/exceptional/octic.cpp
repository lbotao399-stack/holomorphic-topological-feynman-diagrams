// Fixed mod-1009 evaluations of the GL(8) restrictions of the Pfaffian columns.
// Each four-bit symbol denotes a matrix. The least significant one acts first
// from the left on the nested commutator of the remaining symbols.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
using namespace std;
constexpr int P = 1009, probes = 48;
int mod(int x) {
  int y = x % P;
  return y < 0 ? y + P : y;
}
int inv[P];
struct M {
  int a[8][8];
};
using Key = array<uint32_t, 8>;
struct Hash {
  size_t operator()(Key const &k) const {
    uint64_t x = 23;
    for (auto z : k)
      x = x * 0x91e10da5c79e7b1dULL + z;
    return x ^ (x >> 23);
  }
};
unordered_map<uint32_t, M> dataA[probes];
unordered_map<Key, array<uint16_t, probes>, Hash> disks;
M bracket(const M &A, const M &B) {
  M C{};
  for (int i = 0; i < 8; ++i)
    for (int j = 0; j < 8; ++j) {
      int z = 0;
      for (int k = 0; k < 8; ++k)
        z += A.a[i][k] * B.a[k][j] - B.a[i][k] * A.a[k][j];
      C.a[i][j] = mod(z);
    }
  return C;
}
int tracepair(const M &A, const M &B) {
  int z = 0;
  for (int i = 0; i < 8; ++i)
    for (int j = 0; j < 8; ++j)
      z += A.a[i][j] * B.a[j][i];
  return mod(z);
}
const M &word(int row, uint32_t id) {
  auto &D = dataA[row];
  auto i = D.find(id);
  if (i != D.end())
    return i->second;
  assert(id >= 16);
  M m = bracket(word(row, id & 15), word(row, id >> 4));
  return D.emplace(id, m).first->second;
}
int determinant(M a) {
  int ans = 1;
  for (int i = 0; i < 8; ++i) {
    int d = mod(a.a[i][i]);
    if (!d) {
      int k = i + 1;
      for (; k < 8; ++k)
        if ((d = mod(a.a[k][i])))
          break;
      if (k == 8)
        return 0;
      swap(a.a[i], a.a[k]);
      ans = -ans;
    }
    ans = mod(ans * d);
    for (int j = i + 1; j < 8; ++j)
      a.a[i][j] = mod(a.a[i][j]);
    for (int k = i + 1; k < 8; ++k) {
      int x = mod(mod(a.a[k][i]) * inv[d]);
      for (int j = i + 1; j < 8; ++j)
        a.a[k][j] -= x * a.a[i][j];
    }
  }
  return ans;
}
// Fix sign eight positive and run through the other seven by Gray code.
// The result is 2^7 times the multilinear coefficient in det(sum z_i A_i).
int mixed(int r, const Key &K) {
  M m{};
  const M *a[8];
  for (int i = 0; i < 8; ++i) {
    a[i] = &word(r, K[i]);
    for (int j = 0; j < 8; ++j)
      for (int k = 0; k < 8; ++k)
        m.a[j][k] += a[i]->a[j][k];
  }
  int out = determinant(m), mask = 0, sgn = 1;
  for (int j = 1; j < 128; ++j) {
    int flip = __builtin_ctz(j);
    mask ^= 1 << flip;
    int dir = mask & (1 << flip) ? -2 : 2;
    for (int x = 0; x < 8; ++x)
      for (int y = 0; y < 8; ++y)
        m.a[x][y] += dir * a[flip]->a[x][y];
    sgn = -sgn;
    out += sgn * determinant(m);
  }
  return mod(out);
}
void init() {
  for (int i = 1; i < P; ++i)
    for (int j = 1; j < P; ++j)
      if ((i * j) % P == 1)
        inv[i] = j;
  uint32_t x = 23;
  for (int r = 0; r < probes; ++r)
    for (int i = 1; i <= 9; ++i) {
      M A{};
      for (auto &row : A.a)
        for (int &a : row) {
          x = 1664525u * x + 1013904223u;
          a = (x >> 8) % P;
        }
      dataA[r][i] = A;
    }
}
void evaluate(int *out, int count, int size, const uint32_t *keys,
              const int *coeff) {
  assert(count <= probes);
  for (int r = 0; r < count; ++r)
    out[r] = 0;
  for (int j = 0; j < size; ++j, keys += 10) {
    Key k;
    copy_n(keys, 8, k.begin());
    if (disks.size() > 20000)
      disks.clear();
    auto [ix, fresh] = disks.try_emplace(k);
    if (fresh)
      ix->second.fill(P);
    auto &d = ix->second;
    for (int r = 0; r < count; ++r) {
      if (d[r] == P)
        d[r] = mixed(r, k);
      int ans = d[r];
      for (int s = 8; s < 10 && keys[s]; ++s) {
        int b = tracepair(word(r, keys[s] & 15), word(r, keys[s] >> 4));
        ans = mod(ans * b);
      }
      out[r] = mod(out[r] + ans * coeff[j]);
    }
  }
}

int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  init();
  int count, size;
  while (cin >> count >> size) {
    assert(count > 0 && count <= probes && size > 0 && size <= 7776);
    int out[probes], coeff[7776];
    uint32_t keys[7776 * 10];
    for (int j = 0; j < size; ++j) {
      cin >> coeff[j];
      for (int z = 0; z < 10; ++z)
        cin >> keys[j * 10 + z];
    }
    assert(cin);
    evaluate(out, count, size, keys, coeff);
    for (int i = 0; i < count; ++i)
      cout << out[i] << (i + 1 < count ? ' ' : '\n');
  }
}
