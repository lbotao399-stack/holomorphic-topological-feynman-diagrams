// Sweep the last endpoint across the horizontal axis.
// A bit is positive for a counterclockwise triple in increasing x order.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using Key = uint64_t;
using Triple = array<int, 3>;
using Ranks = bitset<720>;
using Disks = bitset<18000>;
struct State {
  int best, price;
};

int number[8][8][8], bits[56];
Key mask = 0;
vector<Triple> bases, extension;
vector<int> weights;
Disks pass[56][2], positive[56];
Ranks less_rank[7][7], allowed[56][2];
int prices[720], area[11];
int base_count = 0, compatible = 0;
unordered_map<Key, State> states;

int sg(int i, int j, int k) { return bits[number[i][j][k]]; }
bool admissible(int i, int j, int k, int sign) {
  for (int a = 0; a < i; a++) {
    int u = sg(a, i, j), v = sg(a, i, k), w = sg(a, j, k);
    if ((u != v) + (v != w) + (w != sign) > 1)
      return false;
  }
  return true;
}
void assign_bit(int b, int sign) {
  bits[b] = sign;
  if (sign)
    mask |= Key(1) << b;
  else
    mask &= ~(Key(1) << b);
}
int value(Disks const &disks) {
  int ret = 0;
  for (size_t t = disks._Find_first(); t < weights.size();
       t = disks._Find_next(t))
    ret += weights[t];
  return ret;
}

void extend(size_t l, Disks const &possible, Ranks const &y) {
  if (l == extension.size()) {
    int score = value(possible);
    for (auto [i, j, k] : extension) {
      int id = number[i][j][k];
      if (bits[id]) {
        // Immediately before this crossing the bit was negative.
        auto it = states.find(mask ^ (Key(1) << id));
        if (it == states.end())
          continue;
        score = max(score, it->second.best + value(possible & positive[id]));
      }
    }
    int price = 1000000000;
    for (size_t i = y._Find_first(); i < 720; i = y._Find_next(i))
      price = min(price, prices[i]);
    assert(y.any() && price < 1000000000);
    compatible += y.count();
    bool fresh = states.emplace(mask, State{score, price}).second;
    assert(fresh);
    return;
  }
  auto [i, j, k] = extension[l];
  int b = number[i][j][k];
  for (int sign = 0; sign <= (i != 0); sign++)
    if (admissible(i, j, k, sign)) {
      assign_bit(b, sign);
      Ranks next = sign ? y & less_rank[j][i] : y;
      if (next.any())
        extend(l + 1, possible & pass[b][sign], next);
    }
}
void visit(size_t l, Disks const &possible, Ranks const &y) {
  if (l == bases.size()) {
    base_count++;
    extend(0, possible, y);
    return;
  }
  auto [i, j, k] = bases[l];
  int b = number[i][j][k];
  for (int sign = 0; sign <= 1; sign++)
    if (admissible(i, j, k, sign)) {
      assign_bit(b, sign);
      Ranks next = y & allowed[b][sign];
      if (next.any())
        visit(l + 1, possible & pass[b][sign], next);
    }
}

// C at vertical infinity is 8. A,B are 0,7.
bool orient(int i, int j, int k) {
  int a = i, b = j, c = k;
  assert(i != j && j != k && i != k);
  if (a > b)
    swap(a, b);
  if (a > c)
    swap(a, c);
  if (b > c)
    swap(b, c);
  return bool(c == 8 || sg(a, b, c)) ^ ((i > j) ^ (i > k) ^ (j > k));
}
Key change(int a, int b, int c) {
  bool s = orient(a, b, c);
  array<int, 8> v{a, 0, 0, 0, 0, 0, 0, b};
  for (int i = 1; i <= 6; i++) {
    int r = 1;
    for (int j = 1; j <= 6; j++)
      if (i != j && orient(j, i, c) == s)
        ++r;
    assert(!v[r]);
    v[r] = i;
  }
  Key out = 0;
  for (int i = 0; i < 8; i++)
    for (int j = i + 1; j < 8; j++)
      for (int k = j + 1; k < 8; k++)
        if (orient(v[i], v[j], v[k]) == s)
          out |= Key(1) << number[i][j][k];
  return out;
}

int choose(int n, int k) {
  int x = 1;
  for (int i = 0; i < k; i++)
    x = x * (n - i) / (i + 1);
  return x;
}
long long bonus() {
  int counts[3][6]{};
  for (int i = 0; i < 9; i++)
    for (int j = i + 1; j < 9; j++)
      for (int k = j + 1; k < 9; k++) {
        int a = (i == 0) + (j >= 7) + (k >= 7);
        if (a == 3)
          continue;
        int m = 0;
        bool s = orient(i, j, k);
        for (int t = 1; t <= 6; t++)
          if (t != i && t != j && t != k)
            m += orient(i, j, t) == s && orient(j, k, t) == s &&
                 orient(k, i, t) == s;
        for (int r = 1; r <= 3 + a; r++)
          counts[a][r] += choose(m, r);
      }
  long long sum = 0;
  int z = 0;
  for (int a = 0; a < 3; a++)
    for (int r = 1; r <= 3 + a; r++)
      if (a != 2 || r != 1)
        sum += 1LL * area[z++] * counts[a][r];
  assert(z == 11);
  return sum;
}

int main() {
  int u = 0;
  // Lexicographic order checks each quadruple on its last triple.
  for (int i = 0; i < 8; i++)
    for (int j = i + 1; j < 8; j++)
      for (int k = j + 1; k < 8; k++) {
        number[i][j][k] = u++;
        (k == 7 ? extension : bases).push_back({i, j, k});
      }
  for (auto &row : pass)
    for (auto &d : row)
      d.set();
  for (int &x : prices)
    cin >> x;
  for (int &x : area)
    cin >> x;
  int w;
  while (cin >> w) {
    int x;
    while (cin >> x && x) {
      int b = abs(x) - 1;
      pass[b][x < 0].reset(weights.size());
      if (x > 0)
        positive[b].set(weights.size());
    }
    assert(cin && w > 0);
    weights.push_back(w);
  }
  assert(weights.size() == 17568);
  array<int, 7> order{0, 1, 2, 3, 4, 5, 6};
  u = 0;
  do {
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < 7; j++)
        if (order[i] < order[j])
          less_rank[i][j].set(u);
    for (auto [i, j, k] : bases)
      for (int a = 0; a <= 1; a++) {
        int x = order[i] > order[j], v = order[i] > order[k],
            w = order[j] > order[k];
        if ((a != x) + (x != v) + (v != w) <= 1)
          allowed[number[i][j][k]][a].set(u);
      }
    ++u;
  } while (next_permutation(order.begin() + 1, order.end()));
  Ranks all;
  all.set();
  Disks initial;
  for (size_t i = 0; i < weights.size(); i++)
    initial.set(i);
  visit(0, initial, all);
  // The worst remaining difference is added to the certificate after division
  // by six.
  long long largest = -1000000000000LL;
  int orbits = 0;
  for (const auto &[key, state] : states) {
    for (int j = 0; j < 56; j++)
      bits[j] = (key >> j) & 1;
    array<int, 3> boundary{0, 7, 8};
    long long gap = 0;
    bool representative = true;
    do {
      Key e = change(boundary[0], boundary[1], boundary[2]);
      if (e < key) {
        representative = false;
        break;
      }
      const auto &v = states.at(e);
      gap += 10000LL * v.best - v.price;
    } while (next_permutation(boundary.begin(), boundary.end()));
    if (representative) {
      ++orbits;
      largest = max(largest, gap - 6 * bonus());
    }
  }
  cout << base_count << " " << states.size() << " " << compatible << " "
       << orbits << " " << largest << "\n";
}
