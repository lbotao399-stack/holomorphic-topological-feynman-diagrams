// Leading marked complex. Use the exterior powers of the E fields except
// (index, power)=(1,0). The index is at most 40 and power at most 6.
// Every letter is 16*index+power, strictly less than 1024.
#include "mixed-six-rank.hpp"

struct Setup {
  int n, m, d, cap;
  template <class F>
  void rec(Word &w, int pos, int len, int index, int deg, int budget, F &f) {
    int r = len - pos;
    if (index < r || deg < 0 || budget < 0)
      return;
    if (!r) {
      if (!index && !deg)
        f(w);
      return;
    }
    int prev = pos ? w[pos - 1] + 1 : 0;
    for (int i = r == 1 ? index : 1; i <= index + 1 - r; ++i) {
      for (int t = r == 1 ? deg : 0; t <= deg; ++t) {
        int a = 16 * i + t;
        if (a < prev || a == 16)
          continue;
        w[pos] = a;
        rec(w, pos + 1, len, index - i, deg - t, budget - max(t - 1, 0), f);
      }
    }
  }
  template <class F> void words(int len, F f) {
    Word w = {};
    rec(w, 0, len, m, d + len - n, cap, f);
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
                      [](int v) { return v % 16 >= 2; });
    };
    stable_sort(arr.begin(), arr.end(), [&](const Word &x, const Word &y) {
      return degree(x) < degree(y);
    });
    for (int i = 0; i < int(arr.size()); i++)
      idx.at(key(arr[i], n)) = i;
  }
  void boundary(const Word &w, Col &y) {
    y.clear();
    for (int i = 0; i <= n; i++) {
      int a = w[i];
      for (int j = i + 1; j <= n; j++) {
        int b = w[j];
        int v = ((a >> 4) + 1) * (b % 16) - ((b >> 4) + 1) * (a % 16);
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

void run(Setup s) {
  auto [nb, out, inc] = ranks<Basis>(s);
  cout << s.n << ' ' << s.m << ' ' << s.d << ' ' << s.cap << ' '
       << nb << ' ' << out << ' ' << inc << endl;
}

int main() {
  init_inv();
  Setup s;
  while (cin >> s.n >> s.m >> s.d >> s.cap) {
    assert(4 <= s.n && s.n <= 5 && 0 <= s.m && s.m <= 40);
    assert(0 <= s.d && s.d <= s.n && 1 <= s.cap && s.cap <= 5);
    run(s);
  }
}
