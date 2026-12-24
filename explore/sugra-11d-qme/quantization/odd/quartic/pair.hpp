#include "poly.hpp"
struct Lookup {
  vector<Key> keys;
  vector<int> first;
  vector<uint32_t> values;
  unsigned mask;
  Lookup(const vector<Terms> &G, bool canonical) {
    struct Pair {
      Key k;
      uint32_t x;
    };
    size_t n = 0;
    for (auto &g : G)
      n += g.size();
    vector<Pair> list;
    list.reserve(n);
    for (unsigned j = 0; j < G.size(); j++)
      for (auto [k, v] : G[j])
        list.push_back({canonical ? key(k) : k, (j << 16) | v});
    sort(list.begin(), list.end(),
         [](auto a, auto b) { return a.k < b.k || (a.k == b.k && a.x < b.x); });
    n = 0;
    for (size_t i = 0; i < list.size(); i++)
      n += i == 0 || list[i - 1].k != list[i].k;
    mask = 1;
    while (mask * 7 < 10 * n)
      mask *= 2;
    keys.resize(mask);
    first.resize(mask);
    mask--;
    values.reserve(n + list.size());
    for (int i = 0; i < int(list.size());) {
      Key k = list[i].k;
      int j = hashkey(k);
      while (keys[j])
        j = (j + 1) & mask;
      keys[j] = k;
      first[j] = values.size();
      do {
        auto a = list[i].x >> 16;
        int t = 0;
        do {
          t += list[i++].x & 65535;
        } while (i < int(list.size()) && list[i].k == k &&
                 (list[i].x >> 16) == a);
        if (t % P)
          values.push_back((a << 16) | (t % P));
      } while (i < int(list.size()) && list[i].k == k);
      values.push_back(0);
    }
  }
  unsigned hashkey(Key x) const {
    x ^= x >> 31;
    x *= 0x9e3779b97f4a7c15ULL;
    x ^= x >> 34;
    return x & mask;
  }
  void acc(Key k, int v, uint64_t *out) const {
    auto j = hashkey(k);
    while (keys[j]) {
      if (keys[j] == k) {
        for (auto p = values.data() + first[j]; *p; p++)
          out[*p >> 16] += v * (*p & 65535);
        return;
      }
      j = (j + 1) & mask;
    }
  }
};
Mono pairGram(const Terms &a, const Lookup &t, int m) {
  vector<uint64_t> ans(m);
  for (auto [k, v] : a)
    t.acc(k, v, ans.data());
  Mono out;
  for (auto x : ans)
    out.push_back(x % P);
  return out;
}
struct Dual {
  Mat chosen, Gram;
  vector<Terms> data;
  Dual(Shape s, const vector<Terms> &G) {
    Lookup t(G, true);
    int m = s.m;
    Eliminate r(m);
    set<Mono> seen;
    int runs = 0;
    for (; runs < 1500 + 100 * m && r.rank < m; runs++) {
      auto g = s.candidate(true);
      Four perm = {0, 1, 2, 3};
      shuffle(perm.begin(), perm.end(), rng);
      for (int &mask : g) {
        int b = mask & 15;
        for (int i = 0; i < 4; i++)
          if (mask >> (4 + i) & 1)
            b |= 1 << (4 + perm[i]);
        mask = b;
      }
      sort(g.begin(), g.end());
      if (g.empty() || !seen.insert(g).second)
        continue;
      auto a = dualpoly(g);
      auto z = pairGram(a, t, m);
      if (r.add(z)) {
        Gram.push_back(z);
        chosen.push_back(g);
        data.push_back(std::move(a));
      }
    }
    cerr << "dual " << s.w << m << " rank " << r.rank << " trials " << runs
         << " time " << timing() << endl;
    assert(r.rank == m);
  }
};
