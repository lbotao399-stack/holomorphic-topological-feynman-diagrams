// Differential from seven to eight slots at ordinary weight twenty.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error "Assertions are required."
#endif
using namespace std;
constexpr int N = 7;
int prime = 251;
bool reverse_pairs = false;
using Vec = array<int, 5>;
using Momenta = array<Vec, 7>;
using State = unordered_map<unsigned, int>;
using Word = unsigned;
using Row = array<int, 15>;
int mod(int64_t x) {
  int y = x % prime;
  return y < 0 ? prime + y : y;
}
int inverse(int x) {
  int y = 1;
  for (int i = prime - 2; i; i >>= 1) {
    if (i & 1)
      y = mod(y * x);
    x = mod(x * x);
  }
  return y;
}
int size_of(int x) { return __builtin_popcount(unsigned(x)); }
int direction(unsigned w, int i) { return (w >> (4 * i)) & 15; }
unsigned replace_slot(unsigned w, int i, int x) {
  return w ^ (unsigned(direction(w, i) ^ x) << (4 * i));
}
int epsilon(array<int, 5> a) {
  int sign = 1;
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < i; ++j) {
      if (a[i] == a[j])
        return 0;
      if (a[i] < a[j])
        sign = -sign;
    }
  return sign;
}
State ten_actions(const Momenta &p, State current, int wanted) {
  int remaining = 10;
  for (int i = reverse_pairs ? 4 : 0; i >= 0 && i < 5;
       i += reverse_pairs ? -1 : 1)
    for (int j = reverse_pairs ? 4 : i + 1; j > i && j < 5;
         j += reverse_pairs ? -1 : 1) {
      --remaining;
      State next;
      for (auto [w, t] : current)
        if (t) {
          int forms = 0;
          for (int k = 0; k < 7; ++k)
            forms += direction(w, k) >= 5;
          for (int k = 0; k < 7; ++k) {
            int c = direction(w, k);
            if (c < 5) {
              if (abs(forms + 1 - wanted) <= remaining) {
                if (c == i)
                  next[replace_slot(w, k, 5 + j)] -= t;
                if (c == j)
                  next[replace_slot(w, k, 5 + i)] += t;
              }
              t = -t;
            } else if (abs(forms - 1 - wanted) <= remaining) {
              for (int l = 0; l < 5; ++l)
                if (p[k][l])
                  for (int x = 0; x < 5; ++x) {
                    int s = epsilon({x, i, j, l, c - 5});
                    if (s)
                      next[replace_slot(w, k, x)] += t * s * p[k][l];
                  }
            }
          }
        }
      for (auto &v : next)
        v.second = mod(v.second);
      current.swap(next);
    }
  return current;
}
int det(const Vec *rows, int mask) {
  if (!mask)
    return 1;
  int value = 0, t = 1;
  for (int a = mask; a; a &= a - 1) {
    int i = __builtin_ctz(unsigned(a));
    if ((*rows)[i])
      value += t * (*rows)[i] * det(rows + 1, mask ^ (1 << i));
    t = -t;
  }
  return value;
}

struct Seed {
  int A, B, K, f[N - 2];
};
struct Group {
  int A, B, K;
  vector<int> ids;
};
constexpr int D = N - 2;
constexpr int POW = []() {
  int p = 1;
  for (int i = 0; i < D; i++)
    p *= N;
  return p;
}();
struct Labels {
  int count = 0;
  int item[N], value[N];
};

struct Moments {
  vector<Vec> data;
  vector<int> touched;

  array<array<Labels, 5>, D> nz;
  Moments() : data(POW) {}
  template <int i> void add(int pos, int mul, const Vec &v, Word w) {
    if constexpr (i == D) {
      Vec &p = data[pos];
      if (!(p[0] | p[1] | p[2] | p[3] | p[4]))
        touched.push_back(pos);
      for (int k = 0; k < 5; k++)
        p[k] = mod(p[k] + v[k] * mul);
    } else {
      const Labels &o = nz[i][w & 7];
      for (int k = 0; k < o.count; k++)
        add<i + 1>(pos + o.item[k], mod(mul * o.value[k]), v, w >> 3);
    }
  }
  void clear() {
    for (int k : touched)
      data[k] = {};
    touched.clear();
  }
};
struct Entry {
  Word w;
  int value, x, y;
};
int main(int argc, char **argv) {
  assert(argc < 3);
  if (argc == 2) {
    if (string(argv[1]) == "reverse")
      reverse_pairs = true;
    else {
      assert(string(argv[1]) == "257");
      prime = 257;
    }
  }
  array<Row, 15> minor{};
  int nr, nc;
  cin >> nr >> nc;
  assert(cin && nr == 15 && nc == 15);
  vector<Seed> S(nc);
  vector<Group> groups;
  for (int t = 0; t < nc; t++) {
    auto &s = S[t];
    int cnt[N]{};
    cin >> s.A >> s.B >> s.K;
    assert(size_of(s.A) == 5 && s.A < (1 << N) && size_of(s.B) == 5 &&
           s.B < (1 << N) && s.K >= 0 && s.K < D);
    cnt[s.K]++;
    cnt[D]++;
    cnt[D + 1]++;
    for (int i = 0; i < N; i++)
      cnt[i] += ((s.A >> i) & 1) + ((s.B >> i) & 1);
    for (int i = 0; i < D; i++) {
      cin >> s.f[i];
      assert(s.f[i] != i && s.f[i] >= 0 && s.f[i] < N);
      cnt[s.f[i]]++;
    }
    for (int n : cnt)
      assert(n >= 2);
    int idx = 0;
    for (; idx < (int)groups.size(); idx++)
      if (groups[idx].A == s.A && groups[idx].B == s.B && groups[idx].K == s.K)
        break;
    if (idx == (int)groups.size())
      groups.push_back({s.A, s.B, s.K, {}});
    groups[idx].ids.push_back(t);
  }
  Moments tab;
  for (int r = 0; r < nr; r++) {
    Vec p[N + 1]{}, tot{};
    int x[N + 1]{};
    for (Vec &z : p)
      for (int h = 0; h < 5; h++) {
        cin >> z[h];
        assert(abs(z[h]) <= 10);
        tot[h] += z[h];
      }
    for (int z : tot)
      assert(!z);
    for (int h = 0; h <= N; h++) {
      cin >> x[h];
      assert(0 <= x[h] && x[h] < 5 && !p[h][x[h]]);
    }
    vector<int> ans(nc);
    for (int i = 0; i <= N; i++)
      for (int j = i + 1; j <= N; j++) {
        int a = p[i][x[j]], b = p[j][x[i]];
        if (!a && !b)
          continue;
        Momenta z{};
        for (int h = 0; h < 5; h++)
          z[0][h] = p[i][h] + p[j][h];
        Word w = 0;
        int k = 1;
        for (int l = 0; l <= N; l++)
          if (l != i && l != j) {
            w = replace_slot(w, k, x[l]);
            z[k++] = p[l];
          }
        int sig = ((i + j - 1) & 1) ? -1 : 1;
        State st;
        st[replace_slot(w, 0, x[i])] += a * sig;
        st[replace_slot(w, 0, x[j])] -= b * sig;
        auto values = ten_actions(z, st, 2);
        if (values.empty())
          continue;
        vector<Entry> by[N][N];
        for (auto [word, val] : values)
          if (val) {
            int a = -1, b = -1;
            Word pack = 0;
            for (int l = 0, m = 0; l < N; l++)
              if (direction(word, l) >= 5) {
                if (a < 0)
                  a = l;
                else
                  b = l;
              } else {
                pack |= Word(direction(word, l)) << (3 * m++);
              }
            assert(a >= 0 && a < b);
            by[a][b].push_back(
                {pack, val, direction(word, a) - 5, direction(word, b) - 5});
          }
        int five[1 << N]{};
        for (int mask = 0; mask < 1 << N; mask++)
          if (size_of(mask) == 5) {
            Vec f[5];
            int q = 0;
            for (int k = 0; k < N; k++)
              if ((mask >> k) & 1)
                f[q++] = z[k];
            five[mask] = mod(det(f, 31));
          }
        for (int a = 0; a < N; a++)
          for (int b = a + 1; b < N; b++) {
            auto &list = by[a][b];
            if (list.empty())
              continue;
            int perm[N], scale[N]{};
            for (int v = 0, j = 0, m = 1; v < N; v++)
              if (v != a && v != b) {
                perm[j] = v;
                scale[v] = m;
                for (int d = 0; d < 5; d++) {
                  auto &nz = tab.nz[j][d];
                  nz.count = 0;
                  for (int h = 0; h < N; h++)
                    if (h != v && z[h][d]) {
                      nz.item[nz.count] = h * m;
                      nz.value[nz.count++] = z[h][d];
                    }
                }
                j++;
                m *= N;
              }
            Vec forms[5][5]{};
            Vec mat[5] = {z[a], {}, z[b], {}, {}};
            for (int x = 0; x < 5; x++)
              for (int y = 0; y < 5; y++)
                if (x != y) {
                  mat[1][x] = mat[3][y] = 1;
                  for (int d = 0; d < 5; d++) {
                    mat[4][d] = 1;
                    forms[x][y][d] = mod(det(mat, 31));
                    mat[4][d] = 0;
                  }
                  mat[1][x] = mat[3][y] = 0;
                }
            for (auto &o : list) {
              auto &v = forms[o.x][o.y];
              if (v[0] | v[1] | v[2] | v[3] | v[4])
                tab.add<0>(0, o.value, v, o.w);
            }
            if (tab.touched.empty())
              continue;
            for (int flip = 0; flip < 2; flip++) {
              perm[D] = flip ? a : b;
              perm[D + 1] = flip ? b : a;
              do {
                int map[1 << N]{}, sg[1 << N]{};
                sg[0] = 1;
                for (int t = 1; t < (1 << N); t++) {
                  int bit = t & (-t), v = perm[__builtin_ctz(bit)], q = t - bit;
                  map[t] = map[q] | (1 << v);
                  sg[t] =
                      (size_of(map[q] & ((1 << v) - 1)) & 1) ? -sg[q] : sg[q];
                }
                int sign = sg[(1 << D) - 1];
                for (auto &g : groups) {
                  int dets = five[map[g.A]] * five[map[g.B]];
                  if (!dets)
                    continue;
                  dets = mod(dets * sign * sg[g.A] * sg[g.B]);
                  auto &cov = z[perm[g.K]];
                  for (int t : g.ids) {
                    int pos = 0;
                    for (int v = 0; v < D; v++)
                      pos += scale[perm[v]] * perm[S[t].f[v]];
                    auto &tv = tab.data[pos];
                    int val = 0;
                    for (int h = 0; h < 5; h++)
                      val += tv[h] * cov[h];
                    ans[t] = mod(ans[t] + dets * val);
                  }
                }
              } while (next_permutation(perm, perm + D));
            }
            tab.clear();
          }
      }
    copy(ans.begin(), ans.end(), minor[r].begin());
  }

  string extra;
  assert(cin && !(cin >> extra));
  int determinant = 1;
  for (int j = 0; j < 15; ++j) {
    int r = j;
    while (r < 15 && !minor[r][j])
      ++r;
    assert(r < 15);
    if (r != j) {
      swap(minor[j], minor[r]);
      determinant = mod(-determinant);
    }
    determinant = mod(determinant * minor[j][j]);
    int d = inverse(minor[j][j]);
    for (int k = j + 1; k < 15; k++) {
      int scalar = mod(minor[k][j] * d);
      for (int l = j; l < 15; l++)
        minor[k][l] = mod(minor[k][l] - scalar * minor[j][l]);
    }
  }
  cout << "length 7, rank 15, prime " << prime << ", "
       << (reverse_pairs ? "reverse" : "forward") << " determinant "
       << determinant << endl;
}
