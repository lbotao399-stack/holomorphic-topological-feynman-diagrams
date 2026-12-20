// Exact 23 by 23 minor for the order-four relative problem.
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
int prime = 251;
bool reverse_pairs = false;
using Vec = array<int, 5>;
using Momenta = array<Vec, 7>;
using State = unordered_map<unsigned, int>;
using Row = array<int, 23>;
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
struct Seed {
  int A, B, C;
  array<int, 6> f;
};
struct Data {
  array<Seed, 22> seed;
  int single;
  array<int, 5> four;
  void read() {
    for (Seed &s : seed) {
      cin >> s.A >> s.B >> s.C;
      assert(0 < s.A && s.A < 128 && size_of(s.A) == 5);
      assert(0 < s.B && s.B < 128 && size_of(s.B) == 5);
      assert(0 < s.C && s.C < 64 && size_of(s.C) == 3);
      int degree[7]{};
      for (int k = 0; k < 7; ++k)
        degree[k] =
            ((s.A >> k) & 1) + ((s.B >> k) & 1) + ((s.C >> k) & 1) + (k == 6);
      for (int i = 0; i < 6; ++i) {
        cin >> s.f[i];
        assert(cin && 0 <= s.f[i] && s.f[i] <= 6 && s.f[i] != i);
        ++degree[s.f[i]];
      }
      for (int n : degree)
        assert(n >= 2);
    }
    cin >> single;
    assert(cin && 2 <= single && single <= 6);
    int support = 1 << single;
    for (int i = 2; i < 7; ++i) {
      int &x = four[i - 2];
      cin >> x;
      assert(cin && 0 < x && x < 128 && size_of(x) == 4 && (x >> i & 1));
      support |= x ^ (1 << i);
    }
    assert(support == 127);
  }
};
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
struct Test {
  array<Vec, 8> p;
  array<int, 8> slot;
  void read() {
    Vec total{};
    for (auto &row : p)
      for (int i = 0; i < 5; ++i) {
        cin >> row[i];
        assert(cin && abs(row[i]) <= 10);
        total[i] += row[i];
      }
    for (int a : total)
      assert(a == 0);
    for (int i = 0; i < 8; ++i) {
      cin >> slot[i];
      assert(cin);
      if (i < 7)
        assert(0 <= slot[i] && slot[i] < 5 && p[i][slot[i]] == 0);
      else
        assert(5 <= slot[i] && slot[i] < 10);
    }
  }
};
// A linear functional in a vector or potential coordinate label.
struct Sparse {
  int length = 0, labels[5], values[5];
  void read(const Vec &v) {
    length = 0;
    for (int i = 0; i < 5; ++i)
      if (mod(v[i])) {
        labels[length] = i;
        values[length++] = mod(v[i]);
      }
  }
  void unit(int i) {
    length = 1;
    labels[0] = i;
    values[0] = 1;
  }
};
struct Matrix {
  // The base-five index is the seven ordered polarization labels.
  array<vector<uint16_t>, 8> tensor;
  const Sparse *factors[7];
  Sparse momentum[7], four[128];
  int five[128];
  void populate(const Momenta &p, const State &input) {
    for (auto &v : tensor)
      v.assign(78125, 0);
    for (int wanted : {1, 7})
      for (auto [word, value] : ten_actions(p, input, wanted))
        if (value) {
          int key = 0, mark = 7, nforms = 0;
          for (int k = 0; k < 7; ++k) {
            int c = direction(word, k);
            if (c >= 5) {
              mark = k;
              ++nforms;
            }
            key = 5 * key + c % 5;
          }
          assert(nforms == wanted);
          tensor[wanted == 1 ? mark : 7][key] = value;
        }
    for (int i = 0; i < 7; ++i)
      momentum[i].read(p[i]);
    for (int x = 0; x < 128; ++x)
      if (size_of(x) >= 4 && size_of(x) <= 5) {
        Vec a[5]{};
        int k = 0;
        for (int i = 0; i < 7; ++i)
          if (x >> i & 1)
            a[k++] = p[i];
        if (k == 5)
          five[x] = mod(det(a, 31));
        else {
          Vec v{};
          for (int i = 0; i < 5; ++i)
            v[i] = (i % 2 ? -1 : 1) * det(a, 31 ^ (1 << i));
          four[x].read(v);
        }
      }
  }
  int contract(const uint16_t *values, int k = 0, int key = 0) const {
    if (k == 7)
      return values[key];
    int x = 0;
    const Sparse &f = *factors[k];
    for (int i = 0; i < f.length; ++i)
      x += f.values[i] * contract(values, k + 1, key * 5 + f.labels[i]);
    return mod(x);
  }
  void evaluate(const Momenta &p, const State &input, const Data &data,
                Row &row) {
    populate(p, input);
    int order[7] = {0, 1, 2, 3, 4, 5, 6};
    do {
      int sign = 1;
      for (int i = 0; i < 6; ++i)
        for (int j = 0; j < i; ++j)
          if (order[j] > order[i])
            sign = -sign;
      int mapped[128]{}, sg[128]{};
      sg[0] = 1;
      for (int v = 1; v < 128; ++v) {
        int bit = v & -v, i = order[__builtin_ctz(unsigned(bit))], z = v - bit;
        mapped[v] = mapped[z] | (1 << i);
        sg[v] = sg[z] * ((size_of(mapped[z] & ((1 << i) - 1)) & 1) ? -1 : 1);
      }
      for (int id = 0; id < 22; ++id) {
        const Seed &s = data.seed[id];
        int b = five[mapped[s.A]] * five[mapped[s.B]];
        if (!b)
          continue;
        int h = s.C | 64;
        factors[order[6]] = &four[mapped[h]];
        if (!factors[order[6]]->length)
          continue;
        for (int j = 0; j < 6; ++j)
          factors[order[j]] = &momentum[order[s.f[j]]];
        int v = contract(tensor[order[6]].data());
        row[id] = mod(row[id] + sign * sg[s.A] * sg[s.B] * sg[h] * v * b);
      }
      int a = order[0], b = order[1], s = 1;
      for (int k = 2; k < 7; ++k) {
        int x = data.four[k - 2];
        factors[order[k]] = &four[mapped[x]];
        s *= sg[x];
        if (!factors[order[k]]->length) {
          s = 0;
          break;
        }
      }
      if (!s)
        continue;
      Sparse first, second;
      factors[a] = &first;
      factors[b] = &second;
      Vec rows[5] = {p[a], {}, p[b], {}, p[order[data.single]]};
      for (int x = 0; x < 5; ++x)
        for (int y = 0; y < 5; ++y)
          if (x != y) {
            rows[1][x] = rows[3][y] = 1;
            int v = det(rows, 31);
            rows[1][x] = rows[3][y] = 0;
            if (!v)
              continue;
            first.unit(x);
            second.unit(y);
            row[22] = mod(row[22] + s * mod(v) * contract(tensor[7].data()));
          }
    } while (next_permutation(order, order + 7));
  }
  Row build(const Test &test, const Data &data) {
    Row row{};
    auto &p = test.p;
    auto &s = test.slot;
    for (int i = 0; i < 7; ++i)
      for (int j = i + 1; j < 8; ++j) {
        Momenta m{};
        for (int h = 0; h < 5; ++h)
          m[0][h] = p[i][h] + p[j][h];
        unsigned w = 0;
        int t = 1;
        for (int k = 0; k < 8; ++k)
          if (k != i && k != j) {
            w = replace_slot(w, t, s[k]);
            m[t++] = p[k];
          }
        State input;
        if (j < 7) {
          int v = (i + j - 1) % 2 ? -1 : 1;
          input[replace_slot(w, 0, s[j])] -= v * p[j][s[i]];
          input[replace_slot(w, 0, s[i])] += v * p[i][s[j]];
        } else {
          int v = i % 2 ? -1 : 1;
          input[replace_slot(w, 0, s[j])] -= v * p[j][s[i]];
          if (s[i] == s[j] - 5)
            for (int h = 0; h < 5; ++h)
              input[replace_slot(w, 0, h + 5)] += v * p[j][h];
        }
        bool ok = false;
        for (auto [word, value] : input)
          ok |= value != 0;
        if (ok)
          evaluate(m, input, data, row);
      }
    return row;
  }
};
int main(int argc, char **argv) {
  if (argc > 1) {
    string which(argv[1]);
    assert(argc == 2 && (which == "reverse" || which == "257"));
    if (which == "257")
      prime = 257;
    else
      reverse_pairs = true;
  }
  array<Test, 23> tests{};
  for (auto &t : tests)
    t.read();
  Data data{};
  data.read();
  string extra;
  assert(!(cin >> extra));
  Matrix matrix{};
  array<Row, 23> basis{};
  int product = 1;
  cout << "pivots";
  for (int i = 0; i < 23; ++i) {
    Row row = matrix.build(tests[i], data);
    for (int j = 0; j < i; ++j) {
      int v = row[j];
      for (int k = j; k < 23; ++k)
        row[k] = mod(row[k] - v * basis[j][k]);
    }
    assert(row[i]);
    cout << " " << row[i];
    product = mod(product * row[i]);
    int scale = inverse(row[i]);
    for (int j = i; j < 23; ++j)
      basis[i][j] = mod(row[j] * scale);
  }
  cout << "\ndeterminant " << product << " mod " << prime << "\n";
}
