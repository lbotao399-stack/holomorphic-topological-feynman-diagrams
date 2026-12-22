#include "five.hpp"
using namespace five;
using T3 = array<int, 3>;
map<T, vector<T3>> slots;
map<T, pair<List, List>> rel;
map<T, vector<Row>> ker;
map<T, vector<pair<T, pair<int, int>>>> tests;
int pos[70][160][70];
int sym(int a, int b) { return min(a, b) + max(a, b) * (max(a, b) + 1) / 2; }
int main() {
  init();
  // One quadratic, one cubic, one ordinary quadratic in U.
  for (int i = 0; i < 70; i++)
    for (int h = 0; h < 160; h++)
      for (int j = 0; j < 70; j++) {
        T t = weight(Q.weight[i] + C.weight[h] + Q.weight[j], 4);
        if (is_sorted(t.begin(), t.end()))
          slots[t].push_back({i, h, j});
      }
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++) {
      A a{};
      a[1] = i;
      a[2] = j;
      rel[weight(Q.weight[i] + Q.weight[j], 2)].first.v.push_back(a);
    }
  for (int i = 0; i < 160; i++) {
    A a{};
    a[1] = i;
    rel[weight(C.weight[i], 2)].second.v.push_back(a);
  }
  for (auto &[t, L] : rel) {
    L.second.start();
    ker[t] = nullmod(L.first, L.second, 2);
    for (int k = 0; k < 70; k++)
      for (int l = k; l < 70; l++) {
        auto w = weight(Q.weight[k] + Q.weight[l], 2);
        for (int i = 0; i < 5; i++)
          w[i] += t[i];
        if (is_sorted(w.begin(), w.end()))
          tests[w].push_back({t, {k, l}});
      }
  }
  int tot = 0, inj = 0, miss = 0;
  for (auto &[t, S] : slots) {
    int n = S.size(), a = 0;
    Sparse g(n, 256), b(12880 + 22050, 12880 + 22050);
    // Symmetric pairing of cubics and a quartic Jacobi change.
    for (auto [i, h, j] : S) {
      Row r;
      pos[i][h][j] = a;
      for (auto [u, z] : QQ[i][j])
        r.emplace_back(sym(u, h), z);
      for (auto [u, z] : CQ[h][i])
        r.emplace_back(12880 + u * 70 + j, z);
      int old = b.rank;
      b.add(r);
      if (b.rank > old)
        g.add({{a, 1}});
      a++;
    }
    // Test the symmetric part in k,l on all two-bracket cycles.
    for (auto &[w, a] : tests[t]) {
      int k = a.first, l = a.second;
      for (auto &b : ker[w]) {
        Row r;
        for (auto [id, c0] : b) {
          int c = c0;
          auto p = rel[w].first.v[id];
          int i = p[1], j = p[2];
          auto put = [&](int x, int y, int w, int z, int s) {
            for (auto [h, v] : QQ[y][w])
              r.emplace_back(pos[x][h][z], mod(s * v * c));
          };
          put(i, j, k, l, 1);
          put(j, i, k, l, -1);
          put(i, j, l, k, 1);
          put(j, i, l, k, -1);
        }
        g.add(r);
        if (g.rank == n)
          break;
      }
      if (g.rank == n)
        break;
    }
    if (g.rank < n) {
      cout << "n " << n << " rank " << g.rank << " inc " << b.rank
           << " missing " << n - g.rank << " weight";
      for (int i : t)
        cout << " " << i;
      cout << endl;
    }
    tot += n;
    inj += b.rank;
    miss += n - g.rank;
  }
  assert(slots.size() == 50 && tot == 28384 && inj == 1390 && !miss);
  cout << slots.size() << " slots " << tot << " incoming " << inj << " miss "
       << miss << endl;
}
