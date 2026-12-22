#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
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
constexpr int p = 1009;
int mod(long long a) {
  int z = a % p;
  return z < 0 ? z + p : z;
}
int inv(int x) {
  int z = 1;
  for (int i = p - 2; i; i >>= 1, x = x * x % p)
    if (i & 1)
      z = z * x % p;
  return z;
}
U mix(U x) {
  x ^= x >> 29;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 31;
  x *= 0x94d049bb133111ebULL;
  return x ^ (x >> 29);
}
int digit(char c) { return c <= '9' ? c - '0' : c - 'a' + 10; }
struct Hash {
  template <class T> size_t operator()(const T &v) const {
    U z = 237;
    for (auto x : v)
      z = 2003 * z + x;
    return mix(z);
  }
};
struct Block {
  int r, f, d;
  int len() const { return r + f; }
  int act() const { return d ? f + d : 0; }
};
struct Plan {
  vector<Block> b;
  vector<int> a;
};
using Key = array<U, 5>;
using Terms = unordered_map<Key, int, Hash>;
constexpr int rows = 8;
int q;
struct Shape {
  vector<int> ht, base, lab;
  int high;
  Shape(string s, int high = 8) : high(high) {
    for (int i = 0; i < digit(s[0]); i++) {
      base.push_back(lab.size());
      int h = 0;
      for (char c : s)
        if (digit(c) > i)
          lab.push_back(++h);
      ht.push_back(h);
    }
    q = lab.size();
    assert(q >= 17 && q <= 21 && ht[0] <= 8);
  }
  static U pack(U act, U pas) { return (act << 32) | pas; }
  void emit(const Plan &z, int sign, Terms &out) {
    int j = 0, h = 0;
    Key k{};
    for (auto u : z.b) {
      int a = u.act();
      U act = 0, rev = 0, pas = 0;
      for (int l = 0; l < a; l++) {
        int x = lab[z.a[j++]];
        act = 16 * act + x;
        rev |= U(x) << (4 * l);
      }
      if (a) {
        U x = act, y = rev;
        for (int i = 1; i < a; i++) {
          x = (x >> 4) | ((x & 15) << (4 * a - 4));
          act = min(act, x);
          y = (y >> 4) | ((y & 15) << (4 * a - 4));
          rev = min(rev, y);
        }
        if (u.f % 2 && act == rev)
          return;
        if (u.f % 2 && act > rev)
          sign = -sign;
        act = min(act, rev);
      }

      for (int l = a; l < u.len(); l++) {
        int x = lab[z.a[j++]];
        if (x > high)
          return;

        if (x == 1)
          pas++;
        else
          pas += U(1) << (x == 2 ? 5 : 9 + 3 * (x - 3));
      }
      U small = 0, prod = 1;
      while (act) {
        small += (act & 15) * prod;
        prod *= 9;
        act >>= 4;
      }
      assert(small < (U(1) << 32));
      k[h++] = pack(small, pas);
    }
    sort(k.begin(), k.begin() + h);
    out[k] += sign;
  }
  int group[21]{}, limit[21]{};
  void walk(const Plan &z, int j, int sign, Terms &out) {
    if (j == ht.size() || ht[j] == 1) {
      emit(z, sign, out);
      return;
    }
    int a = base[j], h = ht[j];
    auto go = [&](auto &&self, int l, int bits, int sign) -> void {
      if (l == h) {
        walk(z, j + 1, sign, out);
        return;
      }
      int i = a + l;
      int lo = 1;
      if (group[i])
        for (int w = a; w < i; w++)
          if (group[w] == group[i])
            lo = lab[w] + 1;
      for (int x = lo; x <= min(h, limit[i]); x++)
        if (!(bits >> x & 1)) {
          lab[i] = x;
          self(self, l + 1, bits | (1 << x),
               __builtin_parity(bits >> (x + 1)) ? -sign : sign);
        }
    };
    go(go, 0, 0, sign);
  }
  Terms eval(const Plan &z) {
    int j = 0, b = 0;
    for (auto u : z.b) {
      b++;
      int ac = u.act();
      int mask = 0;
      for (int k = 0; k < u.len(); k++) {
        int h = z.a[j++];
        group[h] = k < ac && ac == 3 ? b : 0;
        limit[h] = k < ac ? rows : high;
        if (k >= ac) {
          int c = upper_bound(base.begin(), base.end(), h) - base.begin();
          if (mask >> c & 1)
            return {};
          mask |= 1 << c;
        }
      }
    }
    Terms out;
    walk(z, 0, 1, out);
    return out;
  }
};
int get(U y, int i) {
  return i == 0 ? int(y & 31)
                : (i == 1 ? int((y >> 5) & 15)
                          : int((y >> (9 + 3 * (i - 2))) & 7));
}
int pass(U y) {
  int n = 0;
  for (int i = 0; i < rows; i++)
    n += get(y, i);
  return n;
}
int actlen(U y) {
  int n = 0;
  for (; y; y /= 9)
    n++;
  return n;
}
struct Rank {
  vector<vector<int>> piv;
  int rank = 0;
  Rank(int n) : piv(n) {}
  bool push(vector<int> &v) {
    int n = v.size();
    for (int i = 0; i < n; i++)
      if (v[i]) {
        if (piv[i].empty()) {
          int t = inv(v[i]);
          for (int j = i; j < n; j++)
            v[j] = mod(t * v[j]);
          piv[i] = v;
          rank++;
          return true;
        }
        int t = v[i];
        for (int j = i; j < n; j++)
          v[j] = mod(v[j] - t * piv[i][j]);
      }
    return false;
  }
};

U unpack(U x) {
  U u = 0;
  int n = 0;
  while (x) {
    u |= (x % 9) << (4 * n);
    x /= 9;
    n++;
  }
  return u;
}
