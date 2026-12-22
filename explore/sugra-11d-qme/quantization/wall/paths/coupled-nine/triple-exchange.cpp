#include "triple-low.hpp"
namespace five {
using I3 = array<int, 3>;
using I4 = array<int, 4>;
using I5 = array<int, 5>;
int symc(int i, int j) { return min(i, j) + max(i, j) * (max(i, j) + 1) / 2; }
int id4(int i, int j, int k, int l) {
  return trid(i, j, k) + l * (l - 1) * (l - 2) * (l - 3) / 24;
}
int e4[916895], sigma[70][12880], theta[315][12880];
int code3(int i, int j, int k) {
  I3 x{i, j, k};
  sort(x.begin(), x.end());
  return (x[0] * 160 + x[1]) * 160 + x[2];
}
struct Block {
  vector<I4> eta;
  vector<I3> sym, r;
  vector<A> five, six;
  vector<I3> cubic;
};
map<T, Block> blocks5;
int tricode[160 * 160 * 160];
void rows(A a, int n, W w, int k, int l) {
  if (!all_triple && n == 6 && chi(w) + 2 * k < 7)
    return;
  if (!all_triple && n == 5 && -w[0] + 2 * k < 2)
    return;
  if (!k) {
    auto t = weight(w, n);
    if (!is_sorted(t.begin(), t.end()))
      return;
    if (n == 5)
      blocks5[t].five.push_back(a);
    else
      blocks5[t].six.push_back(a);
    return;
  }
  for (int i = l; i < 70; i++) {
    a[n - k] = i;
    rows(a, n, w + Q.weight[i], k - 1, i + 1);
  }
}
void setup() {
  init();
  rows({}, 5, {}, 5, 0);
  rows({}, 6, {}, 6, 0);
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int l = k + 1; l < 70; l++) {
          auto t =
              weight(Q.weight[i] + Q.weight[j] + Q.weight[k] + Q.weight[l], 4);
          if ((!all_triple && t[0] > -2) || !is_sorted(t.begin(), t.end()))
            continue;
          blocks5[t].eta.push_back({i, j, k, l});
        }
  for (int i = 0; i < 160; i++)
    for (int j = i; j < 160; j++) {
      W w = C.weight[i] + C.weight[j];
      for (int k = 0; k < 70; k++) {
        auto t = weight(w + Q.weight[k], 5);
        if ((!all_triple && t[0] > -2) || !is_sorted(t.begin(), t.end()))
          continue;
        blocks5[t].sym.push_back({k, i, j});
      }
      for (int k = j; k < 160; k++) {
        auto t = weight(w + C.weight[k], 6);
        if ((!all_triple && charge(t) < 7) || !is_sorted(t.begin(), t.end()))
          continue;
        blocks5[t].cubic.push_back({i, j, k});
      }
      for (int k = 0; k < 315; k++) {
        auto t = weight(w + D.weight[k], 7);
        if ((!all_triple && charge(t) < 7) || !is_sorted(t.begin(), t.end()))
          continue;
        blocks5[t].r.push_back({k, i, j});
      }
    }
}
map<T, pair<List, List>> pure;
map<T, vector<Row>> ker;
void cycles() {
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++) {
        auto t = weight(Q.weight[i] + Q.weight[j] + Q.weight[k], 3);
        if (!is_sorted(t.begin(), t.end()))
          continue;
        A a{};
        a[1] = i;
        a[2] = j;
        a[3] = k;
        pure[t].first.v.push_back(a);
      }
  for (int i = 0; i < 160; i++)
    for (int j = 0; j < 70; j++) {
      auto t = weight(C.weight[i] + Q.weight[j], 3);
      if (!is_sorted(t.begin(), t.end()))
        continue;
      A a{};
      a[1] = i;
      a[2] = j;
      pure[t].second.v.push_back(a);
    }
  for (auto &[w, p] : pure) {
    p.second.start();
    ker[w] = nullmod(p.first, p.second, 3);
  }
}
template <class F> void quad(int i, int j, int k, int l, F emit) {
  auto pair = [&](int a, int b, int c, int d, int s) {
    for (auto [x, z] : QQ[a][b])
      for (auto [y, w] : QQ[c][d])
        emit(x, y, z * w * s);
  };
  pair(i, j, k, l, 1);
  pair(i, k, j, l, -1);
  pair(i, l, j, k, 1);
}
void eta() {
  int n = 0, m = 0, b = 0;
  for (auto &[t, G] : blocks5)
    if (!G.eta.empty()) {
      Sparse g(G.eta.size(), G.eta.size()), inc(12880, 12880);
      int u = 0;
      Row r;
      for (auto [i, j, k, l] : G.eta) {
        e4[id4(i, j, k, l)] = u;
        r.clear();
        quad(i, j, k, l,
             [&](int x, int y, int z) { r.emplace_back(symc(x, y), z); });
        int p = inc.rank;
        inc.add(r);
        if (inc.rank > p)
          g.add({{u, 1}});
        u++;
      }
      for (int c = 0; c < 70; c++) {
        T a = t, x = weight(Q.weight[c], 1);
        for (int i = 0; i < 5; i++)
          a[i] -= x[i];
        T s = a, p{0, 1, 2, 3, 4};
        sort(s.begin(), s.end());
        stable_sort(p.begin(), p.end(),
                    [&](int i, int j) { return a[i] < a[j]; });
        if (!pure.count(s))
          continue;
        for (auto &v : ker[s]) {
          r.clear();
          for (auto [i, z] : v) {
            A y = pure[s].first.v[i];
            y[4] = c;
            for (int j = 1; j < 4; j++)
              y[j] = makeperm(p, y[j]);
            int e = sign(y, 4);
            if (e)
              r.emplace_back(e4[id4(y[1], y[2], y[3], y[4])], z * e);
          }
          g.add(r);
          if (g.rank == u)
            break;
        }
        if (g.rank == u)
          break;
      }
      assert(g.rank == u);
      n += u;
      m += inc.rank;
      b++;
    }
  assert(all_triple ? (b == 77 && n == 31226 && m == 517)
                    : (b == 76 && n == 25852 && m == 413));
  cout << "eta blocks " << b << " inputs " << n << " incoming " << m << endl;
}
void products() {
  int n = 0, m = 0, b = 0, alt = 0;
  for (auto &[t, G] : blocks5)
    if (!G.sym.empty()) {
      Sparse g(G.sym.size(), 256), inc(315 * 160, 315 * 160);
      bool aa = all_triple || charge(t) >= 7;
      Sparse h(aa ? G.sym.size() : 0, 99999);
      int u = 0;
      Row r;
      for (auto [i, j, k] : G.sym) {
        r.clear();
        sigma[i][symc(j, k)] = u;
        for (auto [d, z] : CQ[j][i])
          r.emplace_back(160 * d + k, z);
        for (auto [d, z] : CQ[k][i])
          r.emplace_back(160 * d + j, z);
        int p = inc.rank;
        inc.add(r);
        if (inc.rank > p)
          g.add({{u, 1}});
        u++;
      }
      auto rows = [&](A a, bool extra) {
        Row z;
        r.clear();
        for (int i = 0; i < 5; i++) {
          int v[4], l = 0;
          for (int j = 0; j < 5; j++)
            if (i != j)
              v[l++] = a[j];
          Row y;
          quad(v[0], v[1], v[2], v[3], [&](int x, int b, int c) {
            int k = sigma[a[i]][symc(x, b)];
            r.emplace_back(k, (i % 2 ? -c : c));
            if (extra)
              y.emplace_back(k, (i % 2 ? -c : c));
          });
          if (extra) {
            if (!i)
              z = y;
            else {
              for (auto [k, s] : z)
                y.emplace_back(k, -s);
              h.add(y);
            }
          }
        }
      };
      for (auto &a : G.five) {
        rows(a, aa && h.rank < u);
        g.add(r);
        if (g.rank == u && (!aa || h.rank == u))
          break;
      }
      int miss = u - g.rank;
      if (miss) {
        Residual k;
        k.build(g);
        k.witness(g);
        for (auto &a : G.five) {
          rows(a, false);
          k.push(g, r);
          if (k.rank == k.m)
            break;
        }
        miss -= k.rank;
      }
      assert(!miss);
      if (aa)
        assert(h.rank == u);
      n += u;
      m += inc.rank;
      b++;
      if (aa)
        alt += u;
    }
  assert(all_triple ? (b == 65 && n == 31452 && m == 1879 && alt == 31452)
                    : (b == 64 && n == 26182 && m == 1559 && alt == 894));
  cout << "symmetric blocks " << b << " inputs " << n << " incoming " << m
       << " alternating " << alt << endl;
}
void cube() {
  int n = 0, b = 0;
  for (auto &[t, G] : blocks5)
    if (!G.cubic.empty()) {
      int u = 0;
      for (auto [i, j, k] : G.cubic)
        tricode[code3(i, j, k)] = u++;
      Sparse g(u, 64);
      Row r;
      for (auto &a : G.six) {
        r.clear();
        for (int j = 1; j < 6; j++) {
          int v[4], l = 0;
          for (int i = 1; i < 6; i++)
            if (i != j)
              v[l++] = a[i];
          quad(v[0], v[1], v[2], v[3], [&](int x, int y, int z) {
            for (auto [b, h] : QQ[a[0]][a[j]])
              r.emplace_back(tricode[code3(x, y, b)], z * h * (j % 2 ? 1 : -1));
          });
        }
        g.add(r);
        if (g.rank == u)
          break;
      }
      assert(g.rank == u);
      n += u;
      b++;
    }
  assert(all_triple ? (b == 81 && n == 21676) : (b == 50 && n == 1800));
  cout << "cube blocks " << b << " inputs " << n << endl;
}
void sym3() {
  // Group the output rows once when all weights are needed.
  map<T, vector<I4>> rows3;
  for (int i = 0; i < 70; i++)
    for (int j = 0; j < 160; j++)
      for (int k = j; k < 160; k++) {
        auto w = Q.weight[i] + C.weight[j] + C.weight[k];
        if (!all_triple && chi(w) < 4)
          continue;
        for (int l = k; l < 160; l++) {
          auto t = weight(w + C.weight[l], 7);
          if ((all_triple || charge(t) >= 7) && is_sorted(t.begin(), t.end()))
            rows3[t].push_back({i, j, k, l});
        }
      }
  int n = 0, b = 0;
  for (auto &[t, G] : blocks5)
    if (!G.r.empty()) {
      int q = 0;
      for (auto [i, j, k] : G.r)
        theta[i][symc(j, k)] = q++;
      Sparse g(q, 64);
      Row r;
      for (auto [i, j, k, l] : rows3[t]) {
        r.clear();
        for (auto [d, z] : CQ[j][i])
          r.emplace_back(theta[d][symc(k, l)], z);
        for (auto [d, z] : CQ[k][i])
          r.emplace_back(theta[d][symc(l, j)], z);
        for (auto [d, z] : CQ[l][i])
          r.emplace_back(theta[d][symc(j, k)], z);
        g.add(r);
        if (g.rank == q)
          break;
      }
      assert(g.rank == q);
      n += q;
      b++;
    }
  assert(all_triple ? (b == 101 && n == 118692) : (b == 77 && n == 23479));
  cout << "three blocks " << b << " inputs " << n << endl;
}
using Triple = array<int, 3>;
int idxpair(int i, int j) { return pairid(i, j); }

map<T, vector<Triple>> in;

Row LQ[24][70];
void linearinit() {
  for (int l = 0; l < 24; l++)
    for (int i = 0; i < 70; i++) {
      auto term = [&](Mon u, Mon v, int z) {
        int k = v.p[u.out];
        if (!k)
          return;
        for (int h = 0; h < 5; h++)
          v.p[h] += u.p[h];
        v.p[u.out]--;
        int g = Q.ids[v.id()];
        if (g >= 0)
          LQ[l][i].emplace_back(g, k * z);
      };
      for (auto [u, z] : L1.terms[l])
        for (auto [v, t] : Q.terms[i]) {
          term(u, v, z * t);
          term(v, u, -z * t);
        }
      compact(LQ[l][i]);
    }
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = 0; k < 70; k++) {
        auto t = weight(Q.weight[i] + Q.weight[j] + Q.weight[k], 3);
        if ((!all_triple && t[0] > -2) || !is_sorted(t.begin(), t.end()))
          continue;
        in[t].push_back({i, j, k});
      }
}
int id[2415][70];
// Evaluate the linear-slot equation on pure three-bracket cycles.
void lin() {
  linearinit();
  int tot = 0, inc = 0, nw = 0;
  for (auto &[t, b] : in) {
    Sparse g(b.size(), b.size()), h(22400, 22400);
    Row r;
    int q = 0;
    for (auto [i, j, k] : b) {
      id[idxpair(i, j)][k] = q;
      r.clear();
      for (auto [m, z] : QQ[i][j])
        r.emplace_back(m * 70 + k, z);
      for (auto [m, z] : QQ[i][k])
        r.emplace_back(11200 + m * 70 + j, z);
      for (auto [m, z] : QQ[j][k])
        r.emplace_back(11200 + m * 70 + i, -z);
      int old = h.rank;
      h.add(r);
      if (h.rank > old)
        g.add({{q, 1}});
      q++;
    }
    for (int l = 0; l < 24; l++) {
      T a = t;
      auto w = weight(L1.weight[l], 0);
      for (int i = 0; i < 5; i++)
        a[i] -= w[i];
      T u = a, p = {0, 1, 2, 3, 4};
      sort(u.begin(), u.end());
      stable_sort(p.begin(), p.end(),
                  [&](int i, int j) { return a[i] < a[j]; });
      if (!pure.count(u))
        continue;
      for (auto &cycle : ker[u]) {
        r.clear();
        for (auto [j, z] : cycle) {
          A x = pure[u].first.v[j];
          for (int i = 1; i <= 3; i++)
            x[i] = makeperm(p, x[i]);
          for (int i = 1; i <= 3; i++) {
            int a = x[i % 3 + 1], b = x[(i + 1) % 3 + 1], s = z;
            if (a > b) {
              s = -s;
              swap(a, b);
            }
            for (auto [h, c] : LQ[l][x[i]])
              r.emplace_back(id[pairid(a, b)][h], c * s);
          }
        }
        g.add(r);
        if (g.rank == g.n)
          break;
      }
      if (g.rank == g.n)
        break;
    }
    tot += q;
    inc += h.rank;
    nw++;
    assert(g.rank == g.n);
  }
  assert(all_triple ? (nw == 38 && tot == 6714 && inc == 979)
                    : (nw == 36 && tot == 4422 && inc == 628));
  cout << "linear weights " << nw << " total " << tot << " incoming " << inc
       << endl;
}

int ch2(W w) { return -w[0] - w[1]; }
void overlap() {
  vector<int> Y, R;
  for (int i = 0; i < 70; i++) {
    if (ch2(Q.weight[i]) == 2)
      Y.push_back(i);
    if (ch2(Q.weight[i]) == 1)
      R.push_back(i);
  }
  int code[160], n = 0;
  for (int i = 0; i < 160; i++)
    if (ch2(C.weight[i]) == 3)
      code[i] = n++;
  assert(Y.size() == 9 && R.size() == 22 && n == 12);
  Sparse g(972 + 540, 972 + 540);
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < 9; j++)
      for (int k = j; k < 9; k++)
        for (int x : R) {
          Row r;
          for (auto [u, z] : QQ[x][Y[j]])
            r.emplace_back((i * 12 + code[u]) * 9 + k, z);
          for (auto [u, z] : QQ[x][Y[k]])
            r.emplace_back((i * 12 + code[u]) * 9 + j, z);
          for (auto [u, z] : QQ[x][Y[i]])
            r.emplace_back(972 + code[u] * 45 + j + k * (k + 1) / 2, z);
          g.add(r);
        }
  assert(g.rank == 1512);
  cout << "Overlap rank " << g.rank << " missing " << g.n - g.rank << endl;
}

} // namespace five
int main() {
  five::setup();
  five::cycles();
  five::lin();
  five::overlap();
  five::eta();
  five::products();
  five::cube();
  five::sym3();
}
