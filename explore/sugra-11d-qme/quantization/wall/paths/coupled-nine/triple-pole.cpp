#include "five.hpp"
using namespace five;
int ch(int i) {
  auto [a, b, c] = qbs[i];
  return (b == 4) + (c == 4) - (a == 4);
}
vector<A> triples;
vector<Row> cycles;
void relations() {
  map<W, pair<List, List>> blocks;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int l = j + 1; l < 70; l++)
        if (ch(i) + ch(j) + ch(l) >= 3) {
          W w = Q.weight[i] + Q.weight[j] + Q.weight[l];
          A a{};
          a[1] = i;
          a[2] = j;
          a[3] = l;
          blocks[w].first.v.push_back(a);
        }
  for (int i = 0; i < 160; i++)
    for (int j = 0; j < 70; j++) {
      W w = C.weight[i] + Q.weight[j];
      auto it = blocks.find(w);
      if (it == blocks.end())
        continue;
      A a{};
      a[1] = i;
      a[2] = j;
      it->second.second.v.push_back(a);
    }
  for (auto &[w, t] : blocks) {
    auto &l = t.first, &p = t.second;
    p.start();
    auto r = nullmod(l, p, 3);
    for (auto &a : r) {
      for (auto &v : a)
        v.first += triples.size();
      cycles.push_back(a);
    }
    triples.insert(triples.end(), l.v.begin(), l.v.end());
  }
  stable_sort(cycles.begin(), cycles.end(),
              [](auto &a, auto &b) { return a.size() < b.size(); });
  cout << "triples " << triples.size() << " cycles " << cycles.size() << endl;
}
using Exp = array<int, 5>;
struct Coord {
  int f;
  Exp a;
  int id;
};

vector<Coord> pairs[70][70];
using Lhs = array<Row, 25>;
// t is the fifth momentum component. Read only negative powers.
// Reduce p_1 u^1 with incidence after both differentiations.
void action(Lhs &rows, int x, int y, int z, int v) {
  for (auto &u : pairs[y][z]) {
    int f = u.f, id = u.id;
    auto put = [&](int g, Exp t, int s) {
      if (t[4] >= 0 || s == 0)
        return;
      assert(t[4] >= -4);
      if (!g && t[0] > 0) {
        for (int h = 1; h <= 4; h++)
          if (t[4] + (h == 4) < 0)
            rows[-5 * (t[4] + (h == 4)) + h].emplace_back(id, -s);
      } else
        rows[-5 * t[4] + g].emplace_back(id, s);
    };
    auto term = [&](int i, int j, int k, int c) {
      auto a = u.a;
      if (f == i) {
        if (a[j]) {
          auto t = a;
          t[j]--;
          put(k, t, -c * a[j]);
        }
        if (a[k]) {
          auto t = a;
          t[k]--;
          put(j, t, -c * a[k]);
        }
      }
      if (a[j]) {
        int s = c * a[j];
        a[j]--;
        if (a[k]) {
          s *= a[k];
          a[k]--;
          a[i]++;
          put(f, a, s);
        }
      }
    };
    auto [i, j, k] = qbs[x];
    term(i, j, k, 2 * v);
    if (i == j)
      term(k, k, k, -v);
    if (i == k)
      term(j, j, j, -v);
  }
}
int nh = 0, ni = 0, nb = 0, fail = 0;
// A fixed horizontal weight and active order determine the exponents
// once the two quadratics and active polarization have been specified.
void solve(W w, int m) {
  int n = 0;
  vector<Row> inc;
  vector<pair<int, int>> used;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++) {
      int c = ch(i) + ch(j);
      if (c < 3)
        continue;
      used.emplace_back(i, j);
      auto v = Q.weight[i] + Q.weight[j];
      for (int f = 0; f < 5; f++) {
        Exp a{};
        bool ok = true;
        for (int l = 0; l < 4; l++) {
          a[l] = v[l] + (f == l) - w[l];
          if (a[l] < 0)
            ok = false;
        }
        if (!ok || (!f && a[0]))
          continue;
        a[4] = m - accumulate(a.begin(), a.begin() + 4, 0);
        if (a[4] >= 0 || c < 2 - a[4] + (f == 4))
          continue;
        pairs[i][j].push_back({f, a, n++});
        Row r;
        for (auto [h, b] : QQ[i][j])
          r.emplace_back(5 * h + f, b);
        inc.push_back(r);
      }
    }
  if (n) {
    Sparse g(n, n), b(800, 800);
    int j = 0;
    for (auto &r : inc) {
      int old = b.rank;
      b.add(r);
      if (b.rank > old)
        g.add({{j, 1}});
      j++;
    }
    for (auto &r : cycles) {
      Lhs u;
      for (auto [id, v] : r) {
        auto a = triples[id];
        int i = a[1], j = a[2], k = a[3];
        action(u, i, j, k, v);
        action(u, j, i, k, -v);
        action(u, k, i, j, v);
      }
      for (auto &z : u)
        if (!z.empty())
          g.add(z);
      if (g.rank == n)
        break;
    }
    if (g.rank != n) {
      if (fail < 15) {
        cout << "m " << m << " w";
        for (int i : w)
          cout << " " << i;
        cout << " n " << n << " b " << b.rank << " missing " << n - g.rank
             << endl;
      }
      fail++;
    }
    nh += n;
    ni += b.rank;
    nb++;
  }
  for (auto [i, j] : used)
    pairs[i][j].clear();
}
void gen(W w, int sum, int i, int a, int m) {
  if (i == 3) {
    if (sum >= a && sum <= 3) {
      w[3] = sum;
      solve(w, m);
    }
    return;
  }
  for (int j = a; j <= 3 && j * (4 - i) <= sum; j++) {
    w[i] = j;
    gen(w, sum - j, i + 1, j, m);
  }
}
int main() {
  init();
  relations();
  for (int m = 4; m <= 15; m++) {
    gen({}, 1 - m, 0, -m - 3, m);
    gen({}, 2 - m, 0, -m - 3, m);
  }
  assert(nb == 1632 && nh == 81373 && ni == 4183 && !fail);
  cout << "Pole blocks " << nb << " coordinates " << nh << " incoming " << ni
       << endl;
}
