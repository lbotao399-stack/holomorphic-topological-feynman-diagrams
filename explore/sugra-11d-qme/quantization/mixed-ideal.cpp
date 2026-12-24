// Positive ideal. Each exterior letter encodes 2048*species + 32*index
// + z degree. All sums of indices are at most 50 and all z sums at most
// 23, so bracket addition never carries to the next digit.
#include "mixed-six-rank.hpp"
namespace ideal {
using Word = array<int, 7>;
// At fixed length, index sum, frequency sum and B count,
// the first n-1 letters determine the final one.
uint64_t key(Word w, int n) {
  assert(n <= 6); // Keys index the middle and lower rows only.
  uint64_t h = 0;
  for (int i = 0; i + 1 < n; i++)
    h = (h << 12) | w[i];
  return h;
}
struct Setup {
  int n, m, b, d, maxa, cost, plus;
  // Include at most maxa quotient slots. Cost 1 also permits one
  // extra E of power two. With plus=1 omit B of index zero.
  bool valid(Word w, int len) {
    int a = b;
    bool mark = false;
    for (int i = 0; i < len - b; ++i) {
      int t = w[i] % 32;
      a += t >= 2;
      mark |= t == 2;
    }
    return a <= maxa || (cost && a == maxa + 1 && mark);
  }
  template <class F>
  void rec(Word &w, int pos, int len, int index, int deg, F &f) {
    int r = len - pos;
    int s = (r <= b);
    if (index < max(0, r - (plus ? 0 : b)) || deg < 0)
      return;
    if (!r) {
      if (!index && !deg && valid(w, len))
        f(w);
      return;
    }
    int prev = pos ? w[pos - 1] + 1 : 0;
    for (int i = r == 1 ? index : 1 - s * (1 - plus); i <= index; ++i) {
      for (int t = r == 1 ? deg : 0; t <= deg; ++t) {
        int a = 2048 * s + 32 * i + t;
        if (a < prev)
          continue;
        w[pos] = a;
        rec(w, pos + 1, len, index - i, deg - t, f);
      }
    }
  }
  template <class F> void words(int len, F f) {
    if (b > len)
      return;
    Word w = {};
    rec(w, 0, len, m, d + len - n, f);
  }
};
struct Basis {
  int n;
  unordered_map<uint64_t, int> idx;
  vector<Word> arr;
  Basis(Setup &s, int len) : n(len) {
    s.words(len, [&](const Word &w) {
      idx.emplace(key(w, n), arr.size());
      arr.push_back(w);
    });
    assert(arr.size() == idx.size());
    auto degree = [&](const Word &w) {
      return count_if(w.begin(), w.begin() + n,
                      [](int v) { return v % 32 >= 2; });
    };
    stable_sort(arr.begin(), arr.end(), [&](const Word &x, const Word &y) {
      return degree(x) < degree(y);
    });
    for (int i = 0; i < arr.size(); i++)
      idx.at(key(arr[i], n)) = i;
  }
  void boundary(const Word &w, Col &y) {
    y.clear();
    for (int i = 0; i <= n; i++) {
      int a = w[i];
      if (a >= 2048)
        break;
      for (int j = i + 1; j <= n; j++) {
        int b = w[j];
        int v = 2 * ((a >> 5) + 1) * (b % 32) -
                (2 * ((b >> 5) % 64) + 2 - (b >> 11)) * (a % 32);
        if (!v)
          continue;
        int t = a + b - 1; // add indices and subtract one z derivative
        Word z = {};
        int r = 0;
        for (int k = 0; k <= n; ++k)
          if (k != i && k != j) {
            if (w[k] == t) {
              r = -1;
              break;
            }
            if (w[k] < t)
              ++r;
            z[k - (k > i) - (k > j) + (w[k] > t)] = w[k];
          }
        if (r == -1)
          continue;
        z[r] = t;
        auto it = idx.find(key(z, n));
        assert(it != idx.end());
        y.emplace_back(it->second, (i + j + r) % 2 ? -v : v);
      }
    }
  }
};

} // namespace ideal
int main() {
  init_inv();
  ideal::Setup s;
  while (cin >> s.n >> s.m >> s.b >> s.d >> s.maxa >> s.cost >> s.plus) {
    assert(3 <= s.n && s.n <= 6 && 1 <= s.m && s.m <= 50 && 0 <= s.d &&
           s.d <= 22 && 0 <= s.b && s.b <= s.maxa && s.maxa <= 7);
    assert((s.plus == 0 || s.plus == 1) && (s.cost == 0 || s.cost == 1));
    auto [dim, left, right] = ranks<ideal::Basis>(s, false);
    cout << s.n << ' ' << s.m << ' ' << s.b << ' ' << s.d << ' ' << s.maxa
         << ' ' << s.cost << ' ' << s.plus << ' ' << dim << ' ' << left << ' '
         << right << ' ' << dim - left - right << endl;
  }
  assert(cin.eof());
}
