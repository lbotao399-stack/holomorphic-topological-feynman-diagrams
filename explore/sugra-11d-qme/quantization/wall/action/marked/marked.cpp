// Mark a distinguished letter and move its adjoint across the remaining slots.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#ifdef NDEBUG
#error Assertions required
#endif
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int p = 1009, limit = 680;
using Vec = array<int, limit>;
bool twisted, marked;
int rows, first, second, third, n, totalN;

int md(long long a) {
  int z = a % p;
  return z < 0 ? z + p : z;
}
int inv(int x) {
  int z = 1;
  for (int k = p - 2; k; k /= 2, x = md(x * x))
    if (k & 1)
      z = md(z * x);
  return z;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 29;
  return x;
}
struct Key {
  array<unsigned, 8> w = {};
  bool operator==(const Key &x) const { return w == x.w; }
};
struct Hash {
  size_t operator()(const Key &y) const {
    U n = 1;
    for (auto x : y.w)
      n = 47 * n + x;
    return mix(n);
  }
};
using Count = unordered_map<Key, int, Hash>;
using Tests = array<Vec, 5>;
unordered_map<unsigned, Tests> vals;
unordered_map<Key, Vec, Hash> saved;
int size4(unsigned w) { return (35 - __builtin_clz(w)) / 4; }
void expand(unsigned w, unsigned pre, unsigned suf, int shift, int sign,
            Tests &out) {
  if (w < 16) {
    U comb = pre | ((w | (suf << 4)) << shift);
    for (int i = 0; i < rows; ++i)
      for (int j = 0; j < 5; ++j)
        out[j][i] += sign * int(mix(comb + ((5ULL * i + 1 + j) << 32)) % p);
    return;
  }
  unsigned a = w & 15;
  expand(w >> 4, pre | (a << shift), suf, shift + 4, sign, out);
  expand(w >> 4, pre, (suf << 4) | a, shift,
         (twisted && size4(w) % 2 == 0) ? sign : -sign, out);
}
const Tests &value(unsigned w) {
  auto [it, fresh] = vals.try_emplace(w);
  if (fresh) {
    it->second = {};
    expand(w, 0, 0, 0, 1, it->second);
    for (auto &x : it->second)
      for (int i = 0; i < rows; ++i)
        x[i] = md(x[i]);
  }
  return it->second;
}
int odd(unsigned w) { return twisted && size4(w) % 2; }

using Small = array<unsigned, 6>;
struct SH {
  size_t operator()(const Small &v) const {
    U a = 123;
    for (auto x : v)
      a = 41 * a + x;
    return mix(a);
  }
};
unordered_map<Small, Vec, SH> tab;
const Vec &valrow(Small t) {
  auto [it, fresh] = tab.try_emplace(t);
  if (fresh) {
    Vec &v = it->second;
    v.fill(1);
    const Tests *q[5];
    int size = 0;
    for (int i = 0; i < 5; i++) {
      if (!t[i])
        continue;
      const Tests &m = value(t[i]);
      if (odd(t[i]))
        q[size++] = &m;
      else
        for (int h = 0; h < rows; h++)
          v[h] = md(v[h] * m[t[5]][h]);
    }
    if (size > 0) {
      array<int, 5> pi{0, 1, 2, 3, 4};
      Vec a{};
      do {
        int sign = 1;
        for (int i = 0; i < size; i++)
          for (int j = i + 1; j < size; j++)
            if (pi[i] > pi[j])
              sign = -sign;
        for (int h = 0; h < rows; h++) {
          int b = sign;
          for (int j = 0; j < size; j++)
            b = b * (*q[j])[t[5] + pi[j]][h] % p;
          a[h] += b;
        }
      } while (next_permutation(pi.begin(), pi.begin() + size));
      for (int h = 0; h < rows; h++)
        v[h] = md(v[h] * a[h]);
    }
  }
  return it->second;
}
int sortrow(Small &u, int d) {
  int sign = 1;
  for (int j = 1; j < d; j++) {
    int k = j;
    while (k > 0 && u[k] < u[k - 1]) {
      if (odd(u[k]) && odd(u[k - 1]))
        sign = -sign;
      swap(u[k], u[k - 1]);
      k--;
    }
    if (k > 0 && u[k] == u[k - 1] && odd(u[k]))
      return 0;
  }
  return sign;
}

// The bracket [u,v] places the associative expansion of u left of v.
template <class F>
void splice(unsigned u, unsigned v, int prefix, unsigned pre, unsigned suf,
            int sign, F &call) {
  if (u < 16) {
    int shift = 4 * (prefix - 1);
    // pre encodes all left insertions, suf encodes the right insertions.
    unsigned joined = pre | ((u | (suf << 4)) << shift);
    call(joined | v, sign);
    return;
  }
  unsigned a = u & 15;
  splice(u >> 4, v, prefix + 1, pre | (a << (4 * (prefix - 1))), suf, sign,
         call);
  splice(u >> 4, v, prefix, pre, (suf << 4) | a,
         (twisted && size4(u) % 2 == 0) ? sign : -sign, call);
}
const Vec &remove_one(const Key &key) {
  auto [it, fresh] = saved.try_emplace(key);
  if (fresh) {
    Vec &d = it->second;
    // Remove slot i, then act by u_i on an opposite-row entry.
    for (int i = 0; i < first; ++i)
      for (int j = first; j < n; ++j) {
        unsigned a = key.w[i], b = key.w[j];
        int base = 1;
        if (odd(a))
          for (int k = i + 1; k < j; ++k)
            if (odd(key.w[k]))
              base = -base;
        // Move a to the position immediately before b. For the reverse
        // term use [b,a]=-(-1)^{ab}[a,b], and move the pair back.
        int secondSign = -1;
        if (odd(b))
          for (int k = i + 1; k < j; ++k)
            if (odd(key.w[k]))
              secondSign = -secondSign;
        auto put = [&](unsigned w, int sgn) {
          for (int m = 0; m < 2; m++) {
            Small l{}, r{};
            int ng = 0, nh = 0;
            for (int k = 0; k < n; k++) {
              if (k == (m ? j : i))
                continue;
              unsigned x = k == (m ? i : j) ? w : key.w[k];
              if (k < first)
                l[ng++] = x;
              else
                r[nh++] = x;
            }
            l[5] = 0;
            r[5] = ng;
            int sign =
                sgn * (m ? secondSign : base) * sortrow(l, ng) * sortrow(r, nh);
            if (!sign)
              continue;
            auto &left = valrow(l);
            auto &right = valrow(r);
            for (int h = 0; h < rows; h++)
              d[h] = md(d[h] + sign * left[h] * right[h]);
          }
        };
        assert(size4(a) + size4(b) <= 8);
        if (size4(a) <= size4(b))
          splice(a, b << (4 * size4(a)), 1, 0, 0, 1, put);
        else
          splice(b, a << (4 * size4(b)), 1, 0, 0, (odd(a) && odd(b)) ? 1 : -1,
                 put);
      }
  }
  return it->second;
}
const Vec &direct(const Key &key) {
  auto [it, fresh] = saved.try_emplace(key);
  if (fresh) {
    Vec &d = it->second;
    for (int a = 0; a < n; a++) {
      int sign = 1;
      array<unsigned, 8> w = key.w;
      for (int i = 0; i < a; i++)
        if (odd(w[i]))
          sign = -sign;
      w[a] = (w[a] << 4) | w[7];
      int nr = 0;
      Vec u;
      u.fill(1);
      for (int r = 0; r < 3; r++) {
        int h = (r == 0 ? first : r == 1 ? second : third);
        if (!h)
          break;
        Small t{};
        t[5] = nr;
        for (int j = 0; j < h; j++)
          t[j] = w[nr++];
        sign *= sortrow(t, h);
        if (!sign)
          break;
        const Vec &b = valrow(t);
        for (int i = 0; i < rows; i++)
          u[i] = md(u[i] * b[i]);
      }
      if (sign)
        for (int i = 0; i < rows; i++)
          d[i] += sign * u[i];
    }
    for (int i = 0; i < rows; i++)
      d[i] = md(d[i]);
  }
  return it->second;
}
struct Plan {
  array<int, 12> pos;
  vector<int> len;
  void use(const array<int, 12> &lab, int sign, Count &out) {
    Key key;
    key.w[7] = marked ? 0 : lab[pos[0]];
    int q = !marked;
    for (int i = 0; i < n; ++i) {
      auto &x = key.w[i];
      int k = len[i];
      for (int j = 0; j < k; ++j)
        x |= lab[pos[q++]] << (4 * j);
      if (k > 1) {
        int a = (x >> (4 * k - 8)) & 15, b = x >> (4 * k - 4);
        if (!twisted && a == b)
          return;
        if (a > b) {
          x ^= ((a ^ b) * 17) << (4 * k - 8);
          if (!twisted)
            sign = -sign;
        }
      }
    }
    // Slot Young map. Alternate columns, then pass to graded symmetric rows.
    for (int c = 0; c < first; c++) {
      int pos = c + min(c, second) + min(c, third);
      int len = 1 + (c < second) + (c < third);
      for (int i = 0; i < len; i++)
        for (int j = i + 1; j < len; j++) {
          auto &x = key.w[pos + i], &y = key.w[pos + j];
          if (x == y && !odd(x))
            return;
        }
    }
    array<int, 6> order{};
    auto go = [&](auto &&next, int col, int sig) -> void {
      if (col < first) {
        int len = 1 + (col < second) + (col < third);
        int start = col + min(col, second) + min(col, third);
        array<int, 3> v{0, 1, 2};
        do {
          int nsg = sig;
          for (int i = 0; i < len; i++) {
            order[col + (i >= 1 ? first : 0) + (i >= 2 ? second : 0)] =
                start + v[i];
            for (int j = 0; j < i; j++)
              if (v[j] > v[i])
                nsg = -nsg;
          }
          next(next, col + 1, nsg);
        } while (next_permutation(v.begin(), v.begin() + len));
        return;
      }
      Key t{};
      t.w[7] = key.w[7];
      for (int i = 0; i < n; i++) {
        t.w[i] = key.w[order[i]];
        for (int j = 0; j < i; j++)
          if (order[j] > order[i] && odd(t.w[j]) && odd(t.w[i]))
            sig = -sig;
      }
      int start = 0;
      for (int len : {first, second, third}) {
        Small u{};
        for (int i = 0; i < len; i++)
          u[i] = t.w[start + i];
        sig *= sortrow(u, len);
        if (!sig)
          return;
        for (int i = 0; i < len; i++)
          t.w[start++] = u[i];
      }
      out[t] += sig;
    };
    go(go, 0, sign);
  }
};
struct Young {
  vector<pair<int, int>> blocks;
  array<int, 12> lab{};
  Young(string sh) {
    string s = sh;
    if (twisted) {
      s.clear();
      for (int j = 1; j <= 12; j++) {
        int c = 0;
        for (char a : sh) {
          assert(a >= '1' && a <= '9');
          c += a - '0' >= j;
        }
        if (c)
          s += c < 10 ? '0' + c : 'a' + c - 10;
      }
    }
    int b = 0;
    for (int j = 0; j < 12; ++j) {
      int h = 0;
      for (char ch : s)
        if ((ch == 'a' ? 10 : ch == 'b' ? 11 : ch == 'c' ? 12 : ch - '0') > j)
          lab[b + h] = h + 1, ++h;
      if (h > 1)
        blocks.push_back({b, h});
      b += h;
    }
    assert(b == totalN);
  }
  void walk(Plan &a, int k, int sign, Count &out) {
    if (k == int(blocks.size())) {
      a.use(lab, sign, out);
      return;
    }
    int b = blocks[k].first, h = blocks[k].second;
    auto go = [&](auto &&self, int j, int x) -> void {
      if (j == h - 1) {
        walk(a, k + 1, x, out);
        return;
      }
      for (int i = j; i < h; ++i) {
        swap(lab[b + j], lab[b + i]);
        self(self, j + 1, i == j ? x : -x);
        swap(lab[b + j], lab[b + i]);
      }
    };
    go(go, 0, sign);
  }
};
int main() {
  string shape;
  int total, target, cut;
  int rank = 0, sums = 0;
  while (cin >> marked >> cut >> twisted >> first >> second >> totalN >>
         shape >> total) {
    third = 0;
    n = first + second;
    target = total;
    assert((n == 5 || n == 4 || n == 6) && first >= second && second >= third &&
           third >= 0);
    assert(first <= 5 && n <= 6 && cut >= 0 && cut <= n);
    assert(marked || (twisted && n == 5 && totalN == 12));
    assert(totalN >= n + 1 && totalN <= 12 && target <= total);
    rows = target + 5;
    assert(rows <= limit);
    Young y(shape);
    vals.clear();
    saved.clear();
    tab.clear();
    vector<Vec> piv(rows);
    for (int col = 0; col < target; ++col) {
      Plan a;
      a.len.resize(n);
      string s;
      cin >> s;
      assert(int(s.size()) == n + 13 && s[n] == '/');
      for (int j = 0; j < n; ++j)
        a.len[j] = s[j] - '0';
      for (int j = 0; j < 12; ++j)
        a.pos[j] =
            s[n + 1 + j] >= 'a' ? 10 + s[n + 1 + j] - 'a' : s[n + 1 + j] - '0';
      for (int j = totalN; j < 12; j++)
        assert(a.pos[j] == j);
      auto b = a.pos;
      sort(b.begin(), b.end());
      for (int j = 0; j < 12; ++j)
        assert(b[j] == j);
      assert(*min_element(a.len.begin(), a.len.end()) >= 1 &&
             accumulate(a.len.begin(), a.len.end(), 0) == totalN - !marked);
      assert(*max_element(a.len.begin(), a.len.end()) <= 7);
      assert(count(a.len.begin(), a.len.end(), 1) <= cut);
      bool accepted = false;
      Count f;
      y.walk(a, 0, 1, f);
      Vec u{};
      for (auto &[key, z] : f)
        if (z) {
          const auto &v = (marked ? remove_one(key) : direct(key));
          for (int i = 0; i < rows; ++i)
            u[i] = md(u[i] + 1LL * z * v[i]);
        }
      for (int i = 0; i < rows; ++i)
        if (u[i]) {
          if (piv[i][i]) {
            int z = u[i];
            for (int j = i; j < rows; ++j)
              u[j] = md(u[j] - z * piv[i][j]);
          } else {
            int z = inv(u[i]);
            for (int j = i; j < rows; ++j)
              piv[i][j] = md(u[j] * z);
            accepted = true;
            break;
          }
        }
      assert(accepted);
      if (vals.size() > 5000)
        vals.clear();
      if (tab.size() > 12000)
        tab.clear();
      if (saved.size() > 15000)
        saved.clear();
    }
    rank += total;
    ++sums;
  }
  assert(cin.eof());
  cout << "joint tests " << sums << " blocks, " << rank
       << " independent columns" << endl;
}
