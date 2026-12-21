// Reuse the original period and projected Pfaffian routines in
// color-spans/values.cpp.
#include <utility>
#include <vector>
using namespace std;
int tail[19], head_[19];
void route() {
  for (auto &row : flow)
    row.fill(0);
  for (int h = 0; h < 3; h++) {
    int parent[14];
    fill_n(parent, 14, -1);
    int root = h + 10;
    vector<int> bfs{root};
    parent[root] = 19;
    for (int i = 0; i < (int)bfs.size(); i++) {
      int v = bfs[i];
      for (int e = 0; e < 19; e++) {
        int w = tail[e] == v ? head_[e] : head_[e] == v ? tail[e] : -1;
        if (w >= 0 && parent[w] == -1) {
          parent[w] = e;
          bfs.push_back(w);
        }
      }
    }
    for (int v = 13; v != root;) {
      int e = parent[v];
      assert(e >= 0);
      flow[h][e] = head_[e] == v ? 1 : -1;
      v = head_[e] == v ? tail[e] : head_[e];
    }
  }
}
// Differentiate the other thirteen areas directly in the split graph.
// Keep the old flag order at the head of the split edge.
pair<F, F> areas(int site, int q, int r) {
  F y[2][19]{}, z[2][19]{};
  for (int h = 0; h < 3; h++)
    for (int e = 0; e < 19; e++)
      for (int d = 0; d < 2; d++) {
        y[d][e] += response[h][e] * F(h == 2 ? -1 : h == d);
        z[d][e] += response[h][e] * F(h == 2 ? (d ? -r : -q) : 0);
      }
  F Z = 1, dz = 0;
  for (int v = 0; v < 13; v++) {
    int ids[3], sg[3], k = 0;
    for (int e = 0; e < 18; e++) {
      if (tail[e] == v) {
        ids[k] = e;
        sg[k++] = -1;
      } else if (head_[e] == v || (e == site && head_[18] == v)) {
        ids[k] = e == site ? 18 : e;
        sg[k++] = 1;
      }
    }
    assert(k == (v >= 10 ? 2 : 3));
    int i = ids[0], j = ids[1];
    F z0 = F(sg[0] * sg[1]) * (y[0][i] * y[1][j] - y[1][i] * y[0][j]);
    F z1 = F(sg[0] * sg[1]) * (z[0][i] * y[1][j] - z[1][i] * y[0][j] +
                               y[0][i] * z[1][j] - y[1][i] * z[0][j]);
    dz = dz * z0 + Z * z1;
    Z = Z * z0;
  }
  return {Z, dz};
}
F physical(int site, int q, int r) {
  // Hard slots (1,0), (0,1) and (-1,-1)-tau Q, soft tau Q.
  const int identity[4] = {0, 1, 2, 3};
  source[0][0] = source[1][1] = 1;
  source[0][1] = source[1][0] = 0;
  source[2][0] = source[2][1] = -1;
  auto [Z, dz] = areas(site, q, r);
  F x = 0;
  for (int h = 0; h < 3; h++)
    x += response[h][site] * F(q * source[h][1] - r * source[h][0]);
  F B1 = 0, B2 = 0;
  // Extract linear and quadratic coefficients of a polynomial of degree <= 6
  // with zero constant term by evaluations at ±1, ±2, ±3.
  int c1[]{0, 45, -9, 1}, c2[]{0, 270, -27, 2};
  for (int b = 1; b <= 3; b++)
    for (int s : {1, -1}) {
      source[2][0] = -1 - b * s * q;
      source[2][1] = -1 - b * s * r;
      F w = density(identity);
      B1 += w * F(s * c1[b]);
      B2 += w * F(c2[b]);
    }
  return x * (B1 * F(60).inverse() * dz + B2 * F(360).inverse() * Z);
}
int main() {
  prepare();
  int id, target;
  while (cin >> id >> target) {
    for (int e = 0; e < 18; e++)
      cin >> tail[e] >> head_[e];
    for (auto &c : cycle)
      for (int e = 0; e < 18; e++) {
        int v;
        cin >> v;
        c[e] = v;
      }
    assert(cin);
    F total = 0;
    for (int e = 0; e < 18; e++)
      t[e] = ((e + 1) * (e + 31) * 7093 + 17) % prime;
    for (int i = 0; i < 18; i++) {
      for (auto &c : cycle)
        c[18] = c[i];
      tail[18] = 13;
      head_[18] = head_[i];
      head_[i] = 13;
      F old = t[i];
      t[i] = t[18] = old * F(2).inverse();
      route();
      solve();
      total +=
          old * (physical(i, -2, -1) + physical(i, 1, -1) + physical(i, 1, 2));
      t[i] = old;
      head_[i] = head_[18];
    }
    assert(target == total.v);
    cout << id << " " << target << " " << total.v << '\n';
  }
}
