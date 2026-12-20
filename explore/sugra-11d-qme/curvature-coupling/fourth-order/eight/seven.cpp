#include "action.hpp"
constexpr int power[] = {1, 5, 25, 125, 625, 3125, 15625, 78125, 390625};
// One paired form determinant, five single determinants and one vector.
struct Seed {
  array<int, 5> H;
  int t, k;
  bool read(istream &in) {
    int w;
    if (!(in >> w))
      return false;
    assert(w == 7);
    in >> H[0];
    assert(in);
    for (int i = 1; i < 5; i++)
      in >> H[i];
    in >> t >> k;
    assert(in);
    assert(t > 0 && t < 8 && k >= 0 && k < 8 && k != 1 && k != 2);
    int deg[8] = {0, 1, 1};
    deg[t]++;
    deg[k]++;
    for (int i = 0; i < 5; i++) {
      int b = H[i];
      assert(b >= 0 && b < 256 && pop(b) == 4 && (b >> (i + 3) & 1));
      for (int j = 0; j < 8; j++)
        deg[j] += b >> j & 1;
    }
    for (int x : deg)
      assert(x >= 2);
    return true;
  }
};
struct Perm {
  int idx[8];
  int map_mask(int a, int &sg) const {
    int mapped = 0;
    for (int k = a; k; k &= k - 1) {
      int j = idx[__builtin_ctz(k)];
      if (pop(mapped >> j) & 1)
        sg = -sg;
      mapped |= 1 << j;
    }
    return mapped;
  }
};
struct Pair {
  int t, i, j;
  int rest[5];
  int rank[8]{};
  int family() const { return (t * 8 + i) * 8 + j; }
  Pair(int a, int b, int c) : t(a), i(b), j(c) {
    assert(i < j && t != i && t != j);
    int k = 0;
    for (int s = 0; s < 8; s++)
      if (s != i && s != j && s != t) {
        rest[k] = s;
        rank[s] = k++;
      }
  }
  int code(int v, int k) const {
    assert(v >= 0 && v < 8 && k >= 0 && k < 8 && v != t && k != i && k != j);
    return 6 * (v - (v > t)) + k - (k > i) - (k > j);
  }
};
struct Step {
  uint8_t H[5];
  int8_t sg;
  unsigned offset;
  int begin, end;
};
struct Orbit {
  vector<Step> steps[512];
  vector<uint8_t> codes;
  Orbit(const vector<Seed> &s) {
    Perm g{{0, 1, 2, 3, 4, 5, 6, 7}};
    do {
      int a = g.idx[1], b = g.idx[2];
      if (a > b)
        swap(a, b);
      Pair pair(g.idx[0], a, b);
      for (int i = 0; i < int(s.size());) {
        int sg = 1;
        Step e{};
        for (int j = 0; j < 5; j++) {
          int z = pair.rank[g.idx[3 + j]];
          e.H[z] = g.map_mask(s[i].H[j], sg);
        }
        e.sg = sg;
        e.offset = unsigned(codes.size());
        e.begin = i;
        do {
          codes.push_back(pair.code(g.idx[s[i].t], g.idx[s[i].k]));
          i++;
        } while (i < int(s.size()) && s[i].H == s[e.begin].H);
        e.end = i;
        steps[pair.family()].push_back(e);
      }
    } while (next_permutation(g.idx, g.idx + 8));
  }
};
struct Lines {
  int n = 0;
  struct Term {
    int code, x;
  };
  Term terms[5];
};
struct Geometry {
  Lines H[5][256];
  bool nz[256]{};
  int K[8][8][8][5][5]{};
  void compute(const Piece &pp) {
    auto &p = pp.p;
    for (int mask = 0; mask < 256; mask++)
      if (pop(mask) == 4) {
        int j[4], s = 0;
        for (int k = mask; k; k &= k - 1)
          j[s++] = __builtin_ctz(k);
        Vec z = wedge(p[j[0]], p[j[1]], p[j[2]], p[j[3]]);
        nz[mask] = nonzero(z);
        for (int h = 0; h < 5; h++) {
          auto &f = H[h][mask];
          f.n = 0;
          for (int x = 0; x < 5; x++)
            if (z[x])
              f.terms[f.n++] = {power[h] * x, z[x]};
        }
      }
    for (int i = 0; i < 8; i++)
      for (int j = i + 1; j < 8; j++)
        for (int k = 0; k < 8; k++)
          if (k != i && k != j)
            for (int x = 0; x < 5; x++) {
              Vec e{};
              e[x] = 1;
              Vec z = wedge(p[i], e, p[j], p[k]);
              for (int y = 0; y < 5; y++)
                K[i][j][k][x][y] = mod(-z[y]);
            }
  }
};
struct StateList {
  struct Item {
    uint8_t xyz[8];
    int a;
  };
  vector<Item> group[8];
  void load(const Terms &q) {
    for (auto &g : group)
      g.clear();
    for (auto [w, a] : q.terms)
      if (int value = mod(a)) {
        Item z{};
        z.a = value;
        int t = -1;
        for (int j = 0; j < 8; j++) {
          int x = get(w, j);
          if (x < 5) {
            assert(t == -1);
            t = j;
          }
          z.xyz[j] = x % 5;
        }
        assert(t != -1);
        group[t].push_back(z);
      }
  }
};
struct Tensor {
  struct Row {
    int stamp = 0;
    uint8_t vals[42];
  };
  struct Dir {
    struct V {
      uint8_t key, x;
    };
    V values[42];
    int n = 0;
  };
  Dir choices[5][5][5];
  Row rows[3125];
  int stamp = 0;
  void fill_pair(const Pair &r, const Piece &pp, const Geometry &g,
                 const StateList &q) {
    ++stamp;
    int t = r.t, i = r.i, j = r.j;
    for (int x = 0; x < 5; x++)
      for (int y = 0; y < 5; y++)
        for (int z = 0; z < 5; z++) {
          auto &v = choices[x][y][z];
          v.n = 0;
          for (int a = 0; a < 8; a++)
            if (a != t && pp.p[a][x])
              for (int b = 0; b < 8; b++)
                if (b != i && b != j && g.K[i][j][b][y][z]) {
                  int h = r.code(a, b);
                  v.values[v.n++] = {
                      uint8_t(h),
                      uint8_t(pp.p[a][x] * g.K[i][j][b][y][z] % 251)};
                }
        }
    for (const auto &item : q.group[t]) {
      const auto &d = item.xyz;
      auto &v = choices[d[t]][d[i]][d[j]];
      if (!v.n)
        continue;
      int key = 0;
      for (int b = 0; b < 5; b++)
        key += power[b] * d[r.rest[b]];
      Row &z = rows[key];
      if (z.stamp != stamp) {
        z.stamp = stamp;
        fill(z.vals, z.vals + 42, 0);
      }
      for (int k = 0; k < v.n; k++) {
        auto h = v.values[k];
        z.vals[h.key] = (z.vals[h.key] + h.x * item.a) % 251;
      }
    }
  }
};
struct Eval {
  ConstantAction action;
  StateList states;
  Geometry g;
  Tensor tab;
  const Orbit &orb;
  Eval(const Orbit &b) : orb(b) {}
  const Lines *f[5]{};
  int n = 0;
  const uint8_t *codes = nullptr;
  int64_t *sum = nullptr;
  template <int i> inline void product(int key, int a) {
    if constexpr (i == 5) {
      const auto &r = tab.rows[key];
      if (r.stamp != tab.stamp)
        return;
      for (int j = 0; j < n; j++)
        sum[j] += a * r.vals[codes[j]];
    } else {
      auto &v = *f[i];
      for (int h = 0; h < v.n; h++) {
        auto z = v.terms[h];
        product<i + 1>(key + z.code, a * z.x % 251);
      }
    }
  }
  void run(const Piece &pp, vector<int> &out) {
    auto &q = action.run(pp, 7, 7);
    states.load(q);
    g.compute(pp);
    vector<int64_t> vals(out.size());
    for (int t = 0; t < 8; t++)
      if (!states.group[t].empty())
        for (int i = 0; i < 8; i++)
          if (i != t)
            for (int j = i + 1; j < 8; j++)
              if (j != t) {
                Pair pa(t, i, j);
                tab.fill_pair(pa, pp, g, states);
                for (const auto &r : orb.steps[pa.family()]) {
                  if (!(g.nz[r.H[0]] && g.nz[r.H[1]] && g.nz[r.H[2]] &&
                        g.nz[r.H[3]] && g.nz[r.H[4]]))
                    continue;
                  for (int l = 0; l < 5; l++)
                    f[l] = &g.H[l][r.H[l]];
                  n = r.end - r.begin;
                  sum = vals.data() + r.begin;
                  codes = orb.codes.data() + r.offset;
                  product<0>(0, r.sg);
                }
              }
    for (int j = 0; j < int(out.size()); j++)
      out[j] = mod(out[j] + vals[j]);
  }
};
int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  ifstream sf(argv[1]);
  assert(sf);
  Seed s{};
  vector<Seed> ss;
  while (s.read(sf))
    ss.push_back(s);
  assert(sf.eof() && !ss.empty());
  Orbit orb(ss);
  Eval eval(orb);
  Row r;
  while (waves::read(cin, r)) {
    vector<int> out(ss.size());
    for (auto &p : collapse(r))
      eval.run(p, out);
    for (size_t i = 0; i < out.size(); i++)
      cout << (i ? " " : "") << out[i];
    cout << endl;
  }
  assert(cin.eof());
}
