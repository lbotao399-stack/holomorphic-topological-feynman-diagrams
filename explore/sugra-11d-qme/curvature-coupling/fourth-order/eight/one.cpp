#include "action.hpp"
constexpr int powers[] = {1, 7, 49, 343, 2401, 16807, 117649, 823543};
struct Seed {
  int a, b, c;
  array<int, 7> f;
  bool valid() const {
    if (a >= 256 || b >= 256 || c >= 128 || a < 0 || b < 0 || c < 0 ||
        pop(a) != 5 || pop(b) != 5 || pop(c) != 3)
      return false;
    int d[8]{};
    for (int i = 0; i < 7; i++) {
      if (f[i] < 0 || f[i] > 7 || f[i] == i)
        return false;
      d[f[i]]++;
    }
    for (int j = 0; j < 8; j++) {
      d[j] += (a >> j & 1) + (b >> j & 1) + (c >> j & 1) + (j == 7);
      if (d[j] < 2)
        return false;
    }
    return true;
  }
};
struct Perm {
  uint8_t pos[8];
  int sign;
  int apply(int x, int &sg) const {
    int mask = 0;
    for (; x; x &= x - 1) {
      int j = pos[__builtin_ctz(x)];
      if (pop(mask >> j) & 1)
        sg = -sg;
      mask |= 1 << j;
    }
    return mask;
  }
};
// Consecutive columns can share all three determinant factors.
struct Group {
  int a, b, c;
  vector<int> cols;
  vector<array<int, 7>> ff;
};
vector<Group> collect(const vector<Seed> &seeds) {
  vector<Group> out;
  for (int k = 0; k < int(seeds.size()); k++) {
    const auto &s = seeds[k];
    if (out.empty() || s.a != out.back().a || s.b != out.back().b ||
        s.c != out.back().c)
      out.push_back({s.a, s.b, s.c, {}, {}});
    out.back().cols.push_back(k);
    out.back().ff.push_back(s.f);
  }
  return out;
}
struct Tiny {
  uint8_t a, b, c;
  int8_t sg;
  uint16_t index;
};
struct Orbit {
  vector<Group> g;
  vector<Perm> permutations[8];
  vector<vector<Tiny>> data[8];
  Orbit(const vector<Seed> &seeds) : g(collect(seeds)) {
    for (int t = 0; t < 8; t++) {
      auto &perms = permutations[t];
      array<int, 7> a{};
      int j = 0;
      for (int i = 0; i < 8; i++)
        if (t != i)
          a[j++] = i;
      do {
        Perm p{};
        p.sign = 1;
        for (int i = 0; i < 7; i++) {
          p.pos[i] = a[i];
          for (int h = 0; h < i; h++)
            if (a[h] > a[i])
              p.sign = -p.sign;
        }
        p.pos[7] = t;
        perms.push_back(p);
      } while (next_permutation(a.begin(), a.end()));
      data[t].resize(g.size());
      for (int k = 0; k < int(g.size()); k++) {
        auto &v = data[t][k];
        v.reserve(perms.size());
        for (int r = 0; r < int(perms.size()); r++) {
          auto &p = perms[r];
          int s = p.sign;
          int x = p.apply(g[k].a, s), y = p.apply(g[k].b, s),
              z = p.apply(g[k].c, s);
          v.push_back(
              {uint8_t(x), uint8_t(y), uint8_t(z), int8_t(s), uint16_t(r)});
        }
        sort(v.begin(), v.end(), [](Tiny i, Tiny j) {
          return (i.a << 16 | i.b << 8 | i.c) < (j.a << 16 | j.b << 8 | j.c);
        });
      }
    }
  }
};
// For one fixed position of the potential, tabulate the seven
// vector contractions using a base-seven address.  The omitted
// address at each vector is its own momentum (transversality).
struct Tensor {
  vector<Vec> raw;
  vector<array<uint8_t, 5>> packed;
  vector<int> touched;
  struct Moves {
    int n = 0;
    struct Step {
      int key, value;
    };
    Step steps[7]{};
  };
  Moves choices[7][5];
  Moves line[7];
  int alp;
  Tensor() : raw(powers[7]), packed(powers[7]) {}
  void reset() {
    for (int i : touched) {
      raw[i] = {};
      packed[i] = {};
    }
    touched.clear();
  }
  template <int h> inline void put(int id, int v) {
    if constexpr (h == 7) {
      auto &r = raw[id];
      if (r[alp] == 0)
        touched.push_back(id);
      r[alp] += v;
      return;
    } else
      for (int i = 0; i < line[h].n; i++) {
        auto s = line[h].steps[i];
        put<h + 1>(id + s.key, (v * s.value) % 251);
      }
  }
  void fill(const Piece &p, const Terms &z, int t) {
    reset();
    int k = 0;
    for (int j = 0; j < 8; j++)
      if (j != t) {
        for (int c = 0; c < 5; c++) {
          Moves &v = choices[k][c];
          v.n = 0;
          for (int b = 0; b < 8; b++)
            if (b != j && p.p[b][c])
              v.steps[v.n++] = {(b - (b > j)) * powers[k], p.p[b][c]};
        }
        k++;
      }
    for (auto [w, a] : z.terms)
      if (get(w, t) >= 5 && mod(a)) {
        alp = get(w, t) - 5;
        k = 0;
        for (int j = 0; j < 8; j++)
          if (j != t) {
            int c = get(w, j);
            assert(c < 5);
            line[k] = choices[k][c];
            k++;
          }
        put<0>(0, mod(a));
      }
    for (int i : touched)
      for (int j = 0; j < 5; j++)
        packed[i][j] = raw[i][j] % 251;
  }
};
inline int fv(const array<uint8_t, 5> &c, const Vec &v) {
  return c[0] * v[0] + c[1] * v[1] + c[2] * v[2] + c[3] * v[3] + c[4] * v[4];
}
struct Eval {
  const Orbit &o;
  ConstantAction act;
  Tensor tab;
  Eval(const Orbit &orb) : o(orb) {}
  void piece(const Piece &p, vector<int> &out) {
    auto &q = act.run(p, 1, 1);
    Vec cross[256]{};
    int D[256]{};
    uint8_t ids[8];
    for (int mask = 0; mask < 256; mask++) {
      int cnt = pop(mask);
      if (cnt != 4 && cnt != 5)
        continue;
      int k = 0;
      for (int h = mask; h; h &= h - 1)
        ids[k++] = __builtin_ctz(h);
      if (cnt == 4)
        cross[mask] = wedge(p.p[ids[0]], p.p[ids[1]], p.p[ids[2]], p.p[ids[3]]);
      else
        D[mask] = dot(cross[mask ^ (1 << ids[4])], p.p[ids[4]]);
    }
    for (int t = 0; t < 8; t++) {
      tab.fill(p, q, t);
      if (tab.touched.empty())
        continue;
      for (int k = 0; k < int(o.g.size()); k++) {
        auto &group = o.g[k];
        auto &v = o.data[t][k];

        for (auto s : v) {
          const int h = D[s.a] * D[s.b];
          if (!h)
            continue;
          auto &co = cross[s.c | (1 << t)];
          if (!(co[0] | co[1] | co[2] | co[3] | co[4]))
            continue;
          // Sort the momentum of the potential past the larger labels of C.
          int sg = (pop(int(s.c) >> t) & 1) ? -s.sg : s.sg;
          const auto &p0 = o.permutations[t][s.index];
          int code[7][8];
          for (int i = 0; i < 7; i++) {
            int a = p0.pos[i], step = powers[a - (a > t)];
            for (int j = 0; j < 8; j++)
              code[i][j] = (p0.pos[j] - (p0.pos[j] > a)) * step;
          }
          int scalar = sg * (h % 251);
          for (int j = 0; j < int(group.ff.size()); j++) {
            auto &f = group.ff[j];
            int idx = code[0][f[0]] + code[1][f[1]] + code[2][f[2]] +
                      code[3][f[3]] + code[4][f[4]] + code[5][f[5]] +
                      code[6][f[6]];
            const auto &v0 = tab.packed[idx];
            out[group.cols[j]] += scalar * (fv(v0, co) % 251);
          }
        }
      }
      for (int &a : out)
        a = mod(a);
    }
  }
};

int main(int argc, char **argv) {
  if (argc != 2)
    return 1;
  ifstream sf(argv[1]);
  assert(sf);
  Seed s{};
  vector<Seed> ss;
  while (sf >> s.a) {
    sf >> s.b >> s.c;
    for (auto &x : s.f)
      sf >> x;
    assert(sf && s.valid());
    ss.push_back(s);
  }
  assert(sf.eof() && !ss.empty());
  Orbit orbit(ss);
  Eval eval(orbit);
  Row row;
  while (waves::read(cin, row)) {
    vector<int> values(ss.size());
    for (auto &p : collapse(row))
      eval.piece(p, values);
    for (size_t i = 0; i < values.size(); i++)
      cout << (i ? " " : "") << values[i];
    cout << endl;
  }
  assert(cin.eof());
}
