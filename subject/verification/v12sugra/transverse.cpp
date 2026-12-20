// Transverse scalar CE test by integer interpolation, including only
// Taylor orders at least two on vectors and at least one on the mark.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

using Vec = std::array<int, 3>;
using Matrix = std::array<Vec, 6>;
using Map = std::array<int, 6>;
using Int = std::int64_t;
using Wide = __int128_t;
constexpr int P = 1009;
constexpr int length = 90;
using Row = std::array<int, length>;

int dot(Vec x, Vec y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; }
Vec exterior(Vec x, Vec y) {
  return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2],
          x[0] * y[1] - x[1] * y[0]};
}
Vec combine(int a, Vec x, int b, Vec y) {
  return {a * x[0] + b * y[0], a * x[1] + b * y[1], a * x[2] + b * y[2]};
}

struct Sample {
  int values[252]{};
  Sample(const Matrix &p, const Matrix &u) {
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++) {
        for (int k = 0; k < 6; k++)
          values[36 * i + 6 * j + k] = dot(exterior(p[i], p[j]), p[k]);
        values[216 + 6 * i + j] = dot(u[i], p[j]);
      }
  }
};

struct Term {
  std::array<unsigned char, 8> factors{};
  int sign{}, weight{};
  Int evaluate(const Sample &sample) const {
    Int value = sign;
    for (int i : factors) {
      value *= sample.values[i];
      if (!value)
        break;
    }
    return value;
  }
};
struct Word {
  std::array<Term, 120> alt;
  int marked;
};
int degree(int target) {
  constexpr int sizes[] = {0, 75, 51, 21, 3};
  return sizes[target];
}

struct Span {
  std::array<Row, length> echelon{};
  int rank = 0;
  bool include(Row x) {
    for (int i = 0; i < length; i++) {
      if (!x[i])
        continue;
      if (!echelon[i][i]) {
        int k = 1;
        while (x[i] * k % P != 1)
          k++;
        for (int j = i; j < length; j++)
          echelon[i][j] = x[j] * k % P;
        rank++;
        return true;
      }
      int multiplier = P - x[i];
      for (int j = i; j < length; j++)
        x[j] = (x[j] + multiplier * echelon[i][j]) % P;
    }
    return false;
  }
};

std::vector<Word> basis() {
  std::mt19937 random(9311);
  auto v = [&]() {
    return Vec{int(random() % 5) - 2, int(random() % 5) - 2,
               int(random() % 5) - 2};
  };
  std::vector<Sample> points;
  for (int h = 0; h < length; h++) {
    Matrix p{}, u{};
    for (int i = 0; i < 6; i++) {
      p[i] = v();
      if (i < 5)
        u[i] = exterior(p[i], v());
    }
    points.emplace_back(p, u);
  }
  std::array<Span, 5> spans{};
  std::vector<Word> words;
  for (int attempt = 0; attempt < 100000 && words.size() < 150; attempt++) {
    std::array<Map, 3> dets{};
    Map dst{}, counts{}, perm = {0, 1, 2, 3, 4, 5};
    for (auto &d : dets) {
      d = perm;
      for (int j = 0; j < 3; j++) {
        std::swap(d[j], d[j + random() % (6 - j)]);
        counts[d[j]]++;
      }
    }
    for (int i = 0; i < 5; i++) {
      dst[i] = (i + 1 + random() % 5) % 6;
      counts[dst[i]]++;
    }
    if (*std::min_element(counts.begin(), counts.begin() + 5) < 2)
      continue;
    int f = counts[5];
    if (!f || spans[f].rank == degree(f))
      continue;
    int n = 0;
    Word word{};
    word.marked = f;
    do {
      auto &t = word.alt[n++];
      t.sign = 1;
      for (int j = 0; j < 3; j++) {
        Map &d = dets[j];
        t.factors[j] = 36 * perm[d[0]] + 6 * perm[d[1]] + perm[d[2]];
      }
      for (int i = 0; i < 5; i++) {
        for (int j = i + 1; j < 5; j++)
          if (perm[i] > perm[j])
            t.sign *= -1;
        t.factors[3 + i] = 216 + 6 * perm[i] + perm[dst[i]];
        if (!perm[i])
          t.weight = counts[i];
      }
    } while (std::next_permutation(perm.begin(), perm.begin() + 5));
    assert(n == 120);
    Row column{};
    for (int i = 0; i < length; i++) {
      Int sum = 0;
      for (const auto &t : word.alt)
        sum += t.evaluate(points[i]) % P;
      column[i] = (sum % P + P) % P;
    }
    if (spans[f].include(column))
      words.push_back(word);
  }
  assert(words.size() == 150);
  for (int f = 1; f < 5; f++) {
    assert(spans[f].rank == degree(f));
    std::cout << "Mark order " << f << " independent invariant columns "
              << spans[f].rank << '\n';
  }
  return words;
}

int lagrange[2][7][7]{};
int main() {
  const auto words = basis();
  for (auto &type : lagrange)
    for (auto &degree : type)
      for (int &a : degree)
        std::cin >> a;
  Matrix p{}, u{};
  Vec mark{};
  for (auto &x : p)
    for (int &v : x)
      std::cin >> v;
  for (auto &v : mark)
    std::cin >> v;
  std::vector<Wide> total(words.size());
  bool control = false;
  for (int sample = 0; sample < 60; sample++) {
    int weight;
    std::cin >> weight;
    for (auto &x : u)
      for (int &v : x)
        std::cin >> v;
    assert(std::cin && weight);
    for (int i = 0; i < 6; i++)
      assert(!dot(p[i], u[i]));
    for (int i = 0; i < 6; i++)
      for (int j = i + 1; j <= 6; j++) {
        int sign = (i + j + (j == 6)) % 2 ? -1 : 1;
        if (j == 6)
          sign *= dot(u[i], mark);
        if (!sign)
          continue;
        for (int h = 0; h <= 6; h++) {
          Matrix q{}, v{};
          int k = 0;
          if (j == 6)
            q[5] = combine(h, p[i], 1, mark);
          else {
            q[5] = mark;
            q[0] = combine(h, p[i], 1, p[j]);
            v[0] = combine(dot(p[j], u[i]), u[j], -h * dot(p[i], u[j]), u[i]);
            assert(dot(q[0], v[0]) == 0);
            k++;
          }
          for (int l = 0; l < 6; l++)
            if (l != i && l != j) {
              q[k] = p[l];
              v[k++] = u[l];
            }
          assert(k == 5);
          Sample evaluation(q, v);
          for (size_t n = 0; n < words.size(); n++) {
            for (const auto &term : words[n].alt) {
              int order = j == 6 ? words[n].marked : term.weight;
              assert(1 <= order && order <= 5);
              int multiplier = lagrange[j == 6][order][h];
              if (multiplier)
                total[n] += Wide(term.evaluate(evaluation)) * multiplier *
                            weight * sign;
            }
          }
        }
      }
    if (!sample)
      control = std::any_of(total.begin(), total.end(),
                            [](Wide i) { return i != 0; });
  }
  assert(control);
  for (auto x : total)
    assert(x == 0);
  std::cout << "All 150 incoming transverse coboundaries vanish. Single-mask "
               "control nonzero.\n";
}
