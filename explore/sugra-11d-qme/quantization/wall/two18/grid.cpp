// Cyclic matrix functionals on a Cartesian grid.  Reuse the validated
// highest vectors and the independent modular eliminator.
#define CYCLIC19_LIBRARY
#include "cyclic19/cyclic.cpp"

struct VM {
  uint16_t a[d * d]{};
  void addprod(const VM &x, const VM &y, int c) {
    assert(-1 <= c && c <= 10);
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++) {
        unsigned v = 0;
        for (int k = 0; k < d; k++)
          v += x.a[d * i + k] * y.a[d * k + j];
        a[d * i + j] = mod(a[d * i + j] + int(v) * c);
      }
  }
  int dot(const VM &y) const {
    int v = 0;
    for (int i = 0; i < d; i++)
      for (int j = 0; j < d; j++)
        v += a[i * d + j] * y.a[j * d + i];
    return v % p;
  }
};

using Line = vector<VM>;
VM lie(const VM &a, const VM &b) {
  VM v;
  v.addprod(a, b, 1);
  v.addprod(b, a, -1);
  return v;
}

struct Grid {
  int count, offset;
  unordered_map<Word, Line> words;
  unordered_map<Block, Line, Hash> sym;
  unordered_map<Block, int, Hash> ids;
  vector<uint16_t> vals;
  Grid(int count, int offset) : count(count), offset(offset) {}
  const Line &word(Word w) {
    auto [it, fresh] = words.try_emplace(w);
    auto &l = it->second;
    if (fresh) {
      l.resize(count);
      if (w < 16) {
        for (int t = 0; t < count; t++)
          for (int k = 0; k < d * d; k++)
            l[t].a[k] = mix(10000ULL * (offset + 2 * t) + 100 * w + k) % p;
      } else {
        auto &x = word(w & 15), &y = word(w >> 4);
        for (int t = 0; t < count; t++) {
          l[t].addprod(x[t], y[t], 1);
          l[t].addprod(y[t], x[t], -1);
        }
      }
    }
    return l;
  }
  // Sum all orderings of a sorted multiset, with multiplicities.
  const Line &partial(const Block &b, int n) {
    if (n == 1)
      return word(b[0]);
    auto [it, fresh] = sym.try_emplace(b);
    auto &l = it->second;
    if (fresh) {
      l.resize(count);
      for (int i = 0; i < n;) {
        int j = i;
        while (i < n && b[i] == b[j])
          i++;
        Block c = b;
        for (int k = j; k < n - 1; k++)
          c[k] = c[k + 1];
        c[n - 1] = 0;
        auto &x = partial(c, n - 1), &y = word(b[j]);
        for (int t = 0; t < count; t++)
          l[t].addprod(x[t], y[t], i - j);
      }
    }
    return l;
  }
  // Cyclicity permits fixing the last entry up to one factor n.
  int put(const Block &b, int n) {
    auto [it, fresh] = ids.try_emplace(b, ids.size());
    if (fresh) {
      Block c = b;
      c[n - 1] = 0;
      auto &x = partial(c, n - 1), &y = word(b[n - 1]);
      for (int t = 0; t < count; t++)
        vals.push_back(x[t].dot(y[t]));
    }
    return it->second;
  }
  void bound() {
    if (sym.size() > 80000)
      sym.clear();
    if (ids.size() > 1000000) {
      ids.clear();
      vals.clear();
    }
  }
};
struct Item {
  int i, j, c;
};
int support(Word w) {
  int v = 0;
  while (w) {
    v |= 1 << ((w & 15) - 1);
    w >>= 4;
  }
  return v;
}

void walk(Young &y, const Plan &plan) {
  int m = plan.len.size(), b = m == 12 ? 6 : 4;
  int k = 0;
  fill(y.groups, y.groups + 20, -1);
  for (int j = 0; j < m; j++) {
    int l = plan.len[j];
    if (l == 1 && j < 2 * b)
      y.groups[plan.perm[k]] = j / 2;
    if (l > 1)
      y.groups[plan.perm[k + l - 1]] = y.groups[plan.perm[k + l - 2]] = j + 6;
    k += l;
  }
  y.terms.clear();
  y.walk(plan, 0, 1);
}
struct Engine {
  Grid A, B, C;
  int maskC;
  int la, lb, ma, mb;
  vector<Item> terms;
  Engine(int m, int rows, int a, int b, int cm = 7)
      : A(rows, 19), B(rows, 20), C(1, 17), maskC(cm), la(m == 12 ? 6 : 10),
        lb(m == 12 ? 6 : 4), ma(a), mb(b) {}

  void record(M &out) {
    terms.clear();
    for (auto &[x, c] : out)
      if (mod(c))
        terms.push_back({A.put(x[0], la), B.put(x[1], lb), mod(c)});
  }

  // Invariance moves one bracket onto the other.  See h119.
  vector<int> reduced(Young &y, const Plan &plan) {
    M out;
    y.build(plan, out);
    int dim = A.count;
    vector<long long> tmp(dim);
    for (auto &term : out)
      if (mod(term.second)) {
        int c = mod(term.second);
        auto &x = term.first[0], &z = term.first[1];
        bool keep = true;
        for (int i = 0; i < 10; i++)
          if (support(x[i]) & ~ma) {
            keep = false;
            break;
          }
        if (!keep)
          continue;
        for (int j = 0; j < 4; j++)
          for (int k = j + 1; k < 4; k++) {
            if (j && z[j] == z[j - 1])
              continue;
            if (k > j + 1 && z[k] == z[k - 1])
              continue;
            if ((support(z[j]) | support(z[k])) & ~ma)
              continue;
            Block w{};
            int u = 0;
            for (int g = 0; g < 4; g++)
              if (g != j && g != k)
                w[u++] = z[g];
            if ((support(w[0]) | support(w[1])) & ~mb)
              continue;
            int r = count(z.begin(), z.begin() + 4, z[j]),
                s = count(z.begin(), z.begin() + 4, z[k]);
            int scale = mod(c * (z[j] == z[k] ? r * (r - 1) / 2 : r * s));
            auto &left = A.word(z[j]), &right = A.word(z[k]);
            int ix = B.put(w, 2);
            for (int i = 0; i < 10; i++) {
              if ((i && x[i - 1] == x[i]) || x[i] == z[j])
                continue;
              int m = count(x.begin(), x.end(), x[i]);
              Block nine = x;
              for (int h = i; h < 9; h++)
                nine[h] = x[h + 1];
              nine[9] = 0;
              auto &v = A.partial(nine, 9), &q = A.word(x[i]);
              int coeff = mod(scale * m);
              for (int h = 0; h < dim; h++)
                tmp[h] = mod(tmp[h] +
                             1LL * coeff * B.vals[ix * dim + h] *
                                 v[h].dot(lie(lie(q[h], left[h]), right[h])));
            }
          }
      }
    vector<int> answer;
    for (auto z : tmp)
      answer.push_back(mod(z));
    return answer;
  }
  // Moving one entry of an alternating pair across the rows kills it.
  // Of ten first-row entries only the six unpaired ones need be tried.
  void shifted(Young &y) {
    la = 8;
    lb = 6;
    M out;
    for (auto &term : y.terms)
      if (term.second) {
        auto &w = term.first;
        int c = term.second;
        int allowed[14];
        for (int j = 0; j < 14; j++) {
          int v = support(w[j]);
          allowed[j] = (!(v & ~ma)) + 2 * (!(v & ~mb));
        }
        for (int l = 8; l < 14; l++)
          if (allowed[l] & 2)
            for (int r = 8; r < l; r++)
              if (allowed[r] & 2) {
                Position z{};
                z[1][4] = w[l];
                z[1][5] = w[r];
                int j = 4;
                for (int i = 8; i < 14; i++)
                  if (i != l && i != r && allowed[i] & 1)
                    z[0][j++] = w[i];
                if (j < 8)
                  continue;
                for (int k = 0; k < 16; k++) {
                  bool good = true;
                  for (int i = 0; i < 4; i++) {
                    int x = 2 * i + ((k >> i) & 1);
                    if (!(allowed[x] & 1) || !(allowed[x ^ 1] & 2)) {
                      good = false;
                      break;
                    }
                    z[0][i] = w[x];
                    z[1][i] = w[x ^ 1];
                  }
                  if (!good)
                    continue;
                  auto q = z;
                  sort(q[0].begin(), q[0].begin() + 8);
                  sort(q[1].begin(), q[1].begin() + 6);
                  auto &t = out[q];
                  t = mod(t + (__builtin_parity(k) ? -c : c));
                }
              }
      }
    record(out);
  }
  // Third four-block on one bracket, its alternating partner,
  // and two first labels. The other two blocks remain independent.
  void hook(Young &y) {
    la = lb = 4;
    M out;
    for (auto &term : y.terms)
      if (term.second) {
        auto &w = term.first;
        int c = term.second;

        auto call = [&](int i, int j, int u, int v, int sgn) {
          if (i / 2 == j / 2)
            return;
          int a[2], b[4] = {i ^ 1, j ^ 1}, na = 0, nb = 2;
          for (int t = 0; t < 6; t++)
            if (t != i / 2 && t != j / 2) {
              if (t == u || t == v) {
                if (w[2 * t] != 1)
                  return;
                b[nb++] = 2 * t + 1;
              } else
                a[na++] = 2 * t;
            }
          if (na != 2)
            return;
          int coeff = ((i ^ j) & 1) ? -c * sgn : c * sgn;
          for (int e = 0; e < 16; e++)
            if (__builtin_popcount(e) == 2) {
              Position z{};
              int r[2] = {};
              for (int i = 0; i < 4; i++) {
                int j = e >> i & 1;
                z[j][r[j]++] = w[b[i]];
              }
              for (int k = 0; k < 4; k++) {
                for (int i = 0; i < 2; i++) {
                  int j = k >> i & 1;
                  z[j][i + 2] = w[a[i]];
                  z[1 - j][i + 2] = w[a[i] + 1];
                }
                Position q = z;
                sort(q[0].begin(), q[0].begin() + 4);
                sort(q[1].begin(), q[1].begin() + 4);
                auto &t = out[q];
                t = mod(t + (__builtin_parity(k) ? -coeff : coeff));
              }
            }
        };
        for (int i = 0; i < 12; i++)
          if (w[i] == 0x21 || w[i] == 0x31 || w[i] == 0x32) {
            int rem = 6 - (w[i] & 15) - (w[i] >> 4);
            for (int j = 0; j < 12; j++)
              if (w[j] == rem && i / 2 != j / 2)

                for (int u = 0; u < 6; u++)
                  if (u != i / 2 && u != j / 2 && w[2 * u] == 1)
                    for (int v = 0; v < u; v++)
                      if (v != i / 2 && v != j / 2 && w[2 * v] == 1)
                        call(i, j, u, v, rem == 2 ? -1 : 1);
          }
      }
    record(out);
  }
  // Edge counts (2,2,2). Two pairs join A,B. Each of the other
  // four pairs supplies one entry of C and one of A or B.
  void triple(Young &y) {
    la = lb = 4;
    M out;
    for (auto &term : y.terms)
      if (term.second) {
        auto &w = term.first;
        int c = term.second;
        int allowed[12];
        for (int j = 0; j < 12; j++)
          allowed[j] = !(support(w[j]) & ~maskC);
        int a[2], b[4];
        Block h{};
        auto pick = [&](auto &&self, int idx, int na, int nb,
                        int sign) -> void {
          if (idx < 6) {
            if (na < 2) {
              a[na] = 2 * idx;
              self(self, idx + 1, na + 1, nb, sign);
            }
            if (nb < 4)
              for (int k = 0; k <= 1; k++)
                if (allowed[2 * idx + k]) {
                  h[nb] = w[2 * idx + k];
                  b[nb] = 2 * idx + (1 - k);
                  self(self, idx + 1, na, nb + 1, sign * (k ? 1 : -1));
                }
            return;
          }
          Block test = h;
          sort(test.begin(), test.begin() + 4);
          int ix = C.put(test, 4);
          int coeff = mod(1LL * sign * c * C.vals[ix]);
          if (!coeff)
            return;
          for (int e = 0; e < 16; e++)
            if (__builtin_popcount(e) == 2) {
              Position z{};
              int r[2] = {};
              bool keep = true;
              for (int i = 0; i < 4; ++i) {
                int j = e >> i & 1;
                if (support(w[b[i]]) & ~(j ? mb : ma)) {
                  keep = false;
                  break;
                }
                z[j][r[j]++] = w[b[i]];
              }
              if (!keep)
                continue;
              for (int k = 0; k < 4; k++) {
                bool good = true;
                for (int i = 0; i < 2; i++) {
                  int j = k >> i & 1;
                  if ((support(w[a[i]]) & ~(j ? mb : ma)) ||
                      (support(w[a[i] + 1]) & ~(j ? ma : mb))) {
                    good = false;
                    break;
                  }
                  z[j][i + 2] = w[a[i]];
                  z[1 - j][i + 2] = w[a[i] + 1];
                }
                if (!good)
                  continue;
                Position q = z;
                sort(q[0].begin(), q[0].begin() + 4);
                sort(q[1].begin(), q[1].begin() + 4);
                auto &u = out[q];
                u = mod(u + (__builtin_parity(k) ? -coeff : coeff));
              }
            }
        };
        pick(pick, 0, 0, 0, 1);
      }
    record(out);
  }
  // A bit in the mask means that the letter may act on this block.
  void build(Young &y, const Plan &plan) {
    int m = plan.len.size(), b = m == 12 ? 6 : 4;
    M out;
    for (auto &term : y.terms)
      if (term.second) {
        auto &w = term.first;
        int c = term.second;
        int fixed = 0, free = 0;
        bool good = true;
        for (int j = 0; j < b; j++) {
          int l = support(w[2 * j]), r = support(w[2 * j + 1]);
          bool a = !(l & ~ma) && !(r & ~mb);
          bool b = !(l & ~mb) && !(r & ~ma);
          if (a && b)
            free |= 1 << j;
          else if (b)
            fixed |= 1 << j;
          else if (!a) {
            good = false;
            break;
          }
        }
        for (int j = 2 * b; j < m && good; j++)
          if (support(w[j]) & ~ma)
            good = false;
        if (!good)
          continue;
        for (int mask = free;; mask = (mask - 1) & free) {
          int t = mask | fixed;
          Position z{};
          for (int j = 0; j < b; j++) {
            int r = (t >> j) & 1;
            z[0][j] = w[2 * j + r];
            z[1][j] = w[2 * j + 1 - r];
          }
          for (int j = b; j < la; j++)
            z[0][j] = w[b + j];
          sort(z[0].begin(), z[0].begin() + la);
          sort(z[1].begin(), z[1].begin() + lb);
          auto &value = out[z];
          value = mod(value + (__builtin_parity(t) ? -c : c));
          if (!mask)
            break;
        }
      }
    record(out);
  }
  vector<int> eval() {
    int m = A.count, r = B.count;
    vector<int> out(m * r);
    assert(terms.size() <= 1000000000ULL);
    sort(terms.begin(), terms.end(),
         [](auto &x, auto &y) { return x.i < y.i; });
    vector<uint64_t> sum(m * r);
    vector<unsigned> row(r);
    for (int i = 0; i < terms.size();) {
      fill(row.begin(), row.end(), 0);
      int id = terms[i].i;
      int j = i;
      while (i < terms.size() && terms[i].i == id && i - j < 3000) {
        auto [x, y, c] = terms[i++];
        for (int h = 0; h < r; h++)
          row[h] += B.vals[y * r + h] * c;
      }
      for (auto &x : row)
        x %= p;
      for (int g = 0; g < m; g++) {
        unsigned x = A.vals[id * m + g];
        for (int h = 0; h < r; h++)
          sum[g * r + h] += x * row[h];
      }
    }
    for (int i = 0; i < m * r; i++)
      out[i] = sum[i] % p;
    return out;
  }
};
int main() {
  int m, t, a, b, g, h, mc, ma, mb;
  string name;
  while (cin >> m >> name >> t >> a >> b >> g >> h >> mc >> ma >> mb) {
    assert((m == 12 || m == 14) && t > 0 && t <= 498);
    Young y(name);
    int n = y.lab.size();
    assert(n <= 18 && n >= m && g >= 0 && g <= 16 && h >= 0 && h <= 16);
    assert(m == 12 || !h || n == 18);
    int width = 1;
    while (width * width < t + 6)
      width++;
    Engine primary(m, width, a, b), third(m, g, ma, mb, mc), extra(m, h, a, b);
    const int nr = width * width + g * g + (m == 14 ? h : h * h);
    vector<vector<int>> rows(nr, vector<int>(t));
    for (int i = 0; i < t; i++) {
      Plan z(n, m);
      walk(y, z);
      primary.build(y, z);
      int at = 0;
      auto add = [&](const vector<int> &v) {
        for (int x : v)
          rows.at(at++)[i] = x;
      };
      add(primary.eval());
      if (g) {
        if (m == 12)
          third.triple(y);
        else
          third.shifted(y);
        add(third.eval());
      }
      if (h) {
        if (m == 14)
          add(extra.reduced(y, z));
        else {
          extra.hook(y);
          add(extra.eval());
        }
      }
      assert(at == nr);
      for (auto *e : {&primary, &extra, &third}) {
        e->A.bound();
        e->B.bound();
        e->C.bound();
      }
    }
    Rank r(t);
    cout << m << " " << name << " " << t;
    int used = 0;
    auto check = [&](int sig, int count) {
      if (!count)
        return;
      while (count-- > 0)
        r.push(std::move(rows[used++]));
      cout << " " << sig << " " << r.rank;
    };
    check(m == 12 ? 66 : 104, width * width);
    check(m == 12 ? 444 : 86, g * g);
    check(m == 12 ? 4441 : 1002, m == 12 ? h * h : h);
    cout << endl;
    assert(used == nr && r.rank == t);
  }
  assert(cin.eof());
}
