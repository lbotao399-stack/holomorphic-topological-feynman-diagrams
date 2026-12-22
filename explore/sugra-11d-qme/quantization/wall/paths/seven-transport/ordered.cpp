// Associated equations at an ordered five-momentum frame.
#include "rank.hpp"
int H = 6;
using Q = array<int, 3>;
using Cub = array<int, 4>;
int qid[5][5][5], cid[5][5][5][5];
vector<Q> qb;
vector<Cub> cb;
struct Data {
  int f;
  Q q, l;
};
void frames() {
  for (auto &x : cid)
    for (auto &y : x)
      for (auto &z : y)
        for (int &w : z)
          w = -1;

  for (int i = 0; i < 5; i++)
    for (int j = 0; j < 5; j++)
      for (int k = j; k < 5; k++) {
        qid[i][j][k] = qid[i][k][j] = (i == j && i == k) ? -1 : qb.size();
        if (i != j || i != k)
          qb.push_back({i, j, k});
        for (int l = k; l < 5; l++) {
          if (i == j && i == k)
            continue;
          array<int, 3> x = {j, k, l};
          do {
            cid[i][x[0]][x[1]][x[2]] = cb.size();
          } while (next_permutation(x.begin(), x.end()));
          cb.push_back({i, j, k, l});
        }
      }
  assert(qb.size() == 70 && cb.size() == 160);
}
int extq(int a, int b, int &s) {
  if (a == b || a < 0 || b < 0)
    return -1;
  if (a > b) {
    swap(a, b);
    s = -s;
  }
  return b * (b - 1) / 2 + a;
}
Q none = {-1, -1, -1};

void extract(Row &r, const Data &g, int z, bool single) {
  if (g.f >= 4)
    return;
  int i = qid[g.q[0]][g.q[1]][g.q[2]];
  if (i < 0)
    return;
  if (single) {
    r.emplace_back(g.f * 70 + i, z);
    return;
  }
  int j = qid[g.l[0]][g.l[1]][g.l[2]];
  int k = extq(i, j, z);
  if (k >= 0)
    r.emplace_back(g.f * 2415 + k, z);
}
template <class F> void action(const Data &t, int i, int j, int w, F emit) {
  assert(i == 4);
  if (i == j)
    emit(t, H * w);
  if (t.q[0] == j) {
    auto h = t;
    h.q[0] = i;
    emit(h, w);
  }
  if (t.l[0] == j) {
    auto h = t;
    h.l[0] = i;
    emit(h, w);
  }
  for (int k = 1; k < 3; k++) {
    if (t.q[k] == i) {
      auto h = t;
      h.q[k] = j;
      emit(h, -w);
    }
    if (t.l[k] == i) {
      auto h = t;
      h.l[k] = j;
      emit(h, -w);
    }
  }
}
template <class F> void low(const Data &t, Q q, int w, F emit) {
  int a = q[0], b = q[1], c = q[2];

  if (a == 4) {
    action(t, a, c, w, [&](auto &h, int z) { action(h, a, b, z, emit); });
    if (a == b)
      action(t, a, c, -w, emit);
  } else {
    auto h = t;
    h.f = a;
    if (t.f == b)
      action(h, 4, c, -w, emit);
    if (t.f == c)
      action(h, 4, b, -w, emit);
  }
}
template <class F> void expand(Q x, int s, F emit) {
  auto [a, b, c] = x;
  emit(x, 2 * s);
  if (a == b)
    emit(Q{c, c, c}, -s);
  if (a == c)
    emit(Q{b, b, b}, -s);
}
Row brackets[70][70];
void rules() {
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++) {
      auto &r = brackets[i][j];
      auto term = [&](Q x, Q y, int z) {
        auto [a, b, c] = x;
        auto [d, e, f] = y;
        if (a == e && cid[d][b][c][f] >= 0)
          r.push_back({cid[d][b][c][f], z});
        if (a == f && cid[d][b][c][e] >= 0)
          r.push_back({cid[d][b][c][e], z});
      };
      expand(qb[i], 1, [&](Q x, int c) {
        expand(qb[j], c, [&](Q y, int w) {
          term(x, y, w);
          term(y, x, -w);
        });
      });
    }
}
using Rel = vector<array<int, 4>>;
vector<Rel> relations;
void read() {
  int m;
  while (cin >> m) {
    assert(m >= 1 && m <= 8);
    Rel r(m);
    for (auto &q : r)
      for (auto &k : q)
        cin >> k;
    assert(cin);
    for (auto t : r)
      assert(abs(t[0]) <= 100 && 0 <= t[1] && t[1] < t[2] && t[2] < t[3] &&
             t[3] < 70);
    relations.push_back(r);
  }
}

// A bracket-valued pair cannot give a nonzero alternating triple.
void hook() {
  Sparse el(70 * 160, 128);
  int rows = 0;
  for (int i = 0; i < 70; i++)
    for (int j = i; j < 70; j++)
      for (int k = 0; k < 70; k++) {
        Row r;
        auto add = [&](int x, int y, int z) {
          if (y == z)
            return;
          int sg = y < z ? 1 : -1;
          for (auto [a, w] : brackets[min(y, z)][max(y, z)])
            r.emplace_back(160 * x + a, sg * w);
        };
        add(i, j, k);
        add(j, i, k);
        if (!r.empty()) {
          rows++;
          el.add(r);
        }
      }
  assert(el.rank == 11200);
  cout << "alternating third argument " << rows << " tests, rank " << el.rank
       << " of " << el.n << endl;
}
// Alternating four quadratics map to the symmetric square of cubic fields.
void bianchi() {
  int n = 160;
  Sparse el(n * (n + 1) / 2, 64);
  int rows = 0;
  for (int i = 0; i < 70; i++)
    for (int j = i + 1; j < 70; j++)
      for (int k = j + 1; k < 70; k++)
        for (int l = k + 1; l < 70; l++) {
          Row r;
          auto pair = [&](int i, int j, int k, int l, int s) {
            for (auto [a, z] : brackets[i][j])
              for (auto [c, y] : brackets[k][l]) {
                int x = min(a, c), t = max(a, c);
                r.emplace_back(t * (t + 1) / 2 + x, s * z * y);
              }
          };
          pair(i, j, k, l, 1);
          pair(i, k, j, l, -1);
          pair(i, l, j, k, 1);
          if (r.empty())
            continue;
          rows++;
          el.add(r);
        }

  assert(el.rank == 12880);
  cout << "four quadratics " << rows << " tests, rank " << el.rank << endl;
}
int weight(Q x) { return (x[0] == 4) - (x[1] == 4) - (x[2] == 4); }
// G(X,Y) equals the alternating action on U plus an arbitrary cubic bracket
// image.
vector<Row> incoming() {
  vector<Row> inc;
  Row r;
  for (int h = 0; h < 4; h++)
    for (int b = 0; b < 70; b++)
      for (int a = 0; a < b; a++) {
        int s = 1, k = h * 2415 + extq(a, b, s);
        assert(k == inc.size());
        r.clear();
        expand(qb[a], 1, [&](Q x, int c) {
          expand(qb[b], c, [&](Q y, int w) {
            auto emit = [&](const Data &g, int z) { extract(r, g, z, true); };
            low({h, y, none}, x, w, emit);
            low({h, x, none}, y, -w, emit);
          });
        });
        for (auto [i, z] : brackets[a][b])
          r.emplace_back(280 + 160 * h + i, z);
        inc.push_back(r);
      }
  return inc;
}
// F(X) obeys the pair relations. Auxiliary columns parameterize the compatible
// cubic value.
void single() {
  Sparse el(920, 920), in(4, 4);
  Row r;
  for (int h = 0; h < 4; h++)
    for (int a = 0; a < 70; a++) {
      int k = h * 70 + a;
      r.clear();
      expand(qb[a], 1, [&](Q x, int c) {
        auto emit = [&](const Data &g, int z) {
          assert(g.f < 4);
          r.emplace_back(g.f, z);
        };
        low({h, none, none}, x, c, emit);
      });
      if (H + weight(qb[a]) < 3)
        el.add({{k, 1}});
      if (H >= 4) {
        int old = in.rank;
        in.add(r);
        if (in.rank > old)
          el.add({{k, 1}});
      }
    }
  for (auto &r : incoming())
    el.add(r);
  assert(in.rank == 4 * (H >= 4) && el.rank == 920);
  cout << "single d " << H << " incoming " << in.rank << " joint " << el.rank
       << endl;
}
// G satisfies the triple relations. Check all compositions used over the
// integers.
void twice() {
  Sparse el(9660, 512), in(920, 920);
  Row r;
  auto inc = incoming();
  int k = 0;
  for (auto &row : inc) {
    int old = in.rank;
    in.add(row);
    if (in.rank > old)
      el.add({{k, 1}});
    k++;
  }
  assert(in.rank == 916);
  vector<long long> compose(920);
  int count = 0;
  for (auto &rel : relations) {
    if (el.rank == el.n)
      break;
    count++;
    for (int v = 0; v < 4; v++) {
      r.clear();
      auto emit = [&](const Data &g, int z) { extract(r, g, z, false); };
      for (auto entry : rel) {
        int w = entry[0], a = entry[1], b = entry[2], c = entry[3];
        expand(qb[a], w, [&](Q x, int u) {
          expand(qb[b], u, [&](Q y, int l) {
            expand(qb[c], l, [&](Q z, int h) {
              low({v, y, z}, x, h, emit);
              low({v, z, x}, y, h, emit);
              low({v, x, y}, z, h, emit);
            });
          });
        });
      }
      for (auto [i, z] : r)
        for (auto [j, y] : inc[i])
          compose[j] += int64_t(z) * y;
      for (auto [i, z] : r)
        for (auto [j, y] : inc[i])
          assert(!compose[j]);
      el.add(r);
    }
  }

  assert(el.rank == 9660);
  cout << "double d " << H << " incoming " << in.rank << " joint " << el.rank
       << " using " << count << " relations" << endl;
}
int main() {
  for (int i = 1; i < P; i++)
    inv[i] = i == 1 ? 1 : P - P / i * inv[P % i] % P;
  frames();
  rules();
  read();
  cout << "prime " << P << " triple relations " << relations.size() << endl;
  hook();
  bianchi();
  for (H = 2; H <= 17; H++)
    single();
  for (H = 5; H <= 16; H++)
    twice();
}
