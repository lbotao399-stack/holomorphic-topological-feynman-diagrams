// The E8 tetrahedron on a Cartan triple and two opposite roots.
// Coordinates are doubled. A zero state stands for a Cartan intermediate.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

#ifdef NDEBUG
#error Assertions are required.
#endif

using namespace std;
using Lattice = array<int, 8>;
// Every component is integral. The bound in colour.md is below 2^59.
struct Gaussian {
  __int128 re, im;
  Gaussian(__int128 a = 0, __int128 b = 0) : re(a), im(b) {}
  Gaussian operator+(Gaussian x) const { return {re + x.re, im + x.im}; }
  Gaussian operator-(Gaussian x) const { return {re - x.re, im - x.im}; }
  Gaussian operator*(Gaussian x) const {
    return {re * x.re - im * x.im, re * x.im + im * x.re};
  }
  Gaussian operator/(__int128 k) const {
    assert(re % k == 0 && im % k == 0);
    return {re / k, im / k};
  }
  void operator*=(Gaussian x) { *this = *this * x; }
  void operator+=(Gaussian x) { *this = *this + x; }
  bool operator==(Gaussian x) const { return re == x.re && im == x.im; }
};
ostream &operator<<(ostream &o, Gaussian x) {
  return o << "(" << (long long)x.re << "," << (long long)x.im << ")";
}
__int128 norm(Gaussian x) { return x.re * x.re + x.im * x.im; }
using Row = array<Gaussian, 3>;

constexpr int root_count = 240;
constexpr int n = root_count + 1;
constexpr int plus_row = n, minus_row = n + 1;
int alpha;
Lattice roots[n], coordinates[n];
int sum_root[n][n], opposite[n], inner[n][n], sign_of[n][n];
Row labels[n + 2], deriv[n + 2];

int dot(const Lattice &a, const Lattice &b) {
  int x = 0;
  for (int i = 0; i < 8; ++i)
    x += a[i] * b[i];
  assert(x % 4 == 0);
  return x / 4;
}

void root_data() {
  Lattice base[8] = {{1, -1, -1, -1, -1, -1, -1, 1}, {2, 2}};
  for (int j = 2; j < 8; ++j) {
    base[j][j - 2] = -2;
    base[j][j - 1] = 2;
  }
  map<Lattice, int> id;
  int size = 0;
  auto insert = [&](Lattice root, Lattice coeff) {
    auto [it, fresh] = id.emplace(root, size);
    if (fresh) {
      assert(size < n);
      roots[size] = root;
      coordinates[size++] = coeff;
    } else {
      assert(coordinates[it->second] == coeff);
    }
  };
  insert({}, {});
  for (int j = 0; j < 8; ++j) {
    Lattice unit{};
    unit[j] = 1;
    insert(base[j], unit);
  }
  for (int i = 1; i < size; ++i)
    for (int j = 0; j < 8; ++j) {
      int m = dot(roots[i], base[j]);
      Lattice next = roots[i], coeff = coordinates[i];
      for (int k = 0; k < 8; ++k)
        next[k] -= m * base[j][k];
      coeff[j] -= m;
      insert(next, coeff);
    }
  assert(size == n);
  int rotations = 0, half = 0;
  for (int i = 1; i < n; ++i) {
    assert(dot(roots[i], roots[i]) == 2);
    int nonzero = 0, negative = 0;
    for (int a : roots[i]) {
      nonzero += a != 0;
      negative += a < 0;
    }
    if (nonzero == 2) {
      ++rotations;
      for (int a : roots[i])
        assert(a == 0 || abs(a) == 2);
    } else {
      ++half;
      assert(negative % 2 == 0);
      for (int a : roots[i])
        assert(abs(a) == 1);
    }
  }
  assert(rotations == 112 && half == 128);
  alpha = id.at({0, 0, 0, 0, 0, 0, 2, -2});
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      inner[i][j] = dot(roots[i], roots[j]);
      Lattice sum{};
      int e = 0;
      for (int k = 0; k < 8; ++k) {
        sum[k] = roots[i][k] + roots[j][k];
        e += coordinates[i][k] * coordinates[j][k];
        for (int l = 0; l < k; ++l)
          e += coordinates[i][k] * coordinates[j][l] * dot(base[k], base[l]);
      }
      sign_of[i][j] = (e % 2) ? -1 : 1;
      auto it = id.find(sum);
      sum_root[i][j] = it == id.end() ? -1 : it->second;
      if (sum_root[i][j] == 0)
        opposite[i] = j;
    }
  cout << "roots " << rotations << " + " << half << '\n';
}

// [E_i,E_j] = eps(i,j) E_(i+j) on roots, [E_i,E_-i] = -H_i.
// Check root triples directly. Cartan brackets follow from addition of weights.
void jacobi() {
  long long tested = 0;
  for (int a = 1; a < n; ++a) {
    assert(sign_of[a][a] == -1 && opposite[opposite[a]] == a);
    for (int b = 1; b < n; ++b) {
      assert(sign_of[a][b] * sign_of[b][a] == (inner[a][b] % 2 ? -1 : 1));
      if (sum_root[a][b] > 0) {
        int c = opposite[sum_root[a][b]];
        assert(sign_of[a][b] == sign_of[b][c]);
      }
      for (int c = 1; c < n; ++c) {
        int root_component = 0;
        Lattice cartan{};
        auto add = [&](int i, int j, int k) {
          int w = sum_root[i][j];
          if (w < 0)
            return;
          if (!w) {
            root_component -= inner[i][k];
            return;
          }
          int t = sum_root[w][k];
          if (t > 0)
            root_component += sign_of[i][j] * sign_of[w][k];
          if (!t)
            for (int l = 0; l < 8; ++l)
              cartan[l] -= sign_of[i][j] * roots[w][l];
        };
        add(a, b, c);
        add(b, c, a);
        add(c, a, b);
        assert(!root_component && cartan == Lattice{});
        ++tested;
      }
    }
  }
  cout << "ordered root triples " << tested << " Jacobi zero\n";
}

void cartans() {
  for (int i = 0; i < n; ++i) {
    auto r = roots[i];
    labels[i] = {Gaussian(r[0], r[1]), Gaussian(r[2], r[3]),
                 Gaussian(r[6], r[7])};
    long long square = 0;
    for (auto a : labels[i])
      square += norm(a);
    assert(square <= 8);
  }
  labels[plus_row][0] = 2;
  labels[minus_row][1] = 2;
}

Gaussian det(const Row &a, const Row &b, const Row &c) {
  return a[0] * (b[1] * c[2] - b[2] * c[1]) +
         a[1] * (b[2] * c[0] - b[0] * c[2]) +
         a[2] * (b[0] * c[1] - b[1] * c[0]);
}

struct Chain {
  int input, output;
  // If input is Cartan the first step applies -first_root as a covector.
  // If output is Cartan the last step returns -last_root as a vector.
  int first_root, last_root, coefficient;
  vector<array<int, 5>> patterns;
};

vector<Chain> paths(int kind) {
  // 0: no perturbation. +1 or -1: one. +2 or -2: both, indicated sign first.
  vector<Chain> out;
  int r = kind > 0 ? alpha : opposite[alpha];
  int first = r == alpha ? plus_row : minus_row;
  int second = r == alpha ? minus_row : plus_row;
  for (int a = 0; a < n; ++a) {
    if (!kind) {
      if (a)
        out.push_back({a, a, 0, 0, 1, {{a, a, a, a, a}}});
      continue;
    }
    int b = sum_root[a][r];
    if (b < 0)
      continue;
    if (abs(kind) == 1) {
      Chain item{a, b, a ? 0 : r, b ? 0 : r, (a && b) ? sign_of[r][a] : 1, {}};
      for (int i = 0; i < 5; ++i) {
        if ((!a && i) || (!b && i != 4))
          continue;
        array<int, 5> pat{};
        for (int k = 0; k < 5; ++k)
          pat[k] = k < i ? a : k == i ? first : b;
        item.patterns.push_back(pat);
      }
      out.push_back(item);
    } else {
      int factor = !a ? 1 : !b ? -2 : sign_of[r][a] * sign_of[opposite[r]][b];
      Chain item{a, a, a ? 0 : r, a ? 0 : opposite[r], factor, {}};
      for (int i = 0; i < 5; ++i)
        for (int j = i + 1; j < 5; ++j) {
          if ((!a && (i || j != 4)) || (!b && j != i + 1))
            continue;
          array<int, 5> pat{};
          for (int k = 0; k < 5; ++k)
            pat[k] = k == i ? first : k == j ? second : i < k && k < j ? b : a;
          item.patterns.push_back(pat);
        }
      out.push_back(item);
    }
  }
  return out;
}

int join(const Chain &a, const Chain &b, int u) {
  // The inserted adjoint matrix at the spoke has weight u.
  if (!u)
    return a.output ? 1 : 0;
  if (!a.output)
    return inner[u][a.last_root];
  if (!b.input)
    return -inner[b.first_root][a.output];
  return sign_of[u][a.output];
}

int central(const Chain &a, const Chain &b, const Chain &c, int u, int v,
            int w) {
  // f^{uvw} for the Euclidean root metric. A Cartan spoke also includes
  // the pairing with the outside vertex, which acts by its incoming weight.
  if (!u)
    return inner[v][a.output];
  if (!v)
    return inner[w][b.output];
  if (!w)
    return inner[u][c.output];
  assert(sum_root[u][v] == opposite[w]);
  return sign_of[u][v];
}

Gaussian evaluate(int first, int second, int third) {
  auto A = paths(first), B = paths(second), C = paths(third);
  Gaussian ans{};
  for (const auto &a : A)
    for (const auto &b : B) {
      int u = sum_root[opposite[a.output]][b.input];
      if (u < 0)
        continue;
      int partial = join(a, b, u) * a.coefficient * b.coefficient;
      if (!partial)
        continue;
      for (const auto &c : C) {
        int v = sum_root[opposite[b.output]][c.input];
        if (v < 0)
          continue;
        int w = sum_root[opposite[c.output]][a.input];
        if (w < 0)
          continue;
        long long z = partial * c.coefficient * join(b, c, v) * join(c, a, w) *
                      central(a, b, c, u, v, w);
        if (!z)
          continue;
        assert(abs(z) <= 16);
        for (const auto &r : a.patterns)
          for (const auto &s : b.patterns)
            for (const auto &t : c.patterns) {
              Gaussian value(z), slope;
              for(int i=0; i<5; ++i){
                auto &p=labels[r[i]],&q=labels[s[i]],&h=labels[t[i]];
                auto d=det(p,q,h);
                auto dd=det(deriv[r[i]],q,h)+det(p,deriv[s[i]],h)+det(p,q,deriv[t[i]]);
                slope=slope*d+value*dd; value*=d;
              }
              ans += slope;
            }
      }
    }

  return ans / (1LL << 15);
}

int main(){
  root_data();
  cartans();
  for(int b=0;b<2;++b){
    Gaussian both;
    for(int sign:{1,-1}){
      for(int i=0;i<n;++i){
        auto r=roots[i];
        labels[i][0]=Gaussian(sign*r[0],r[1]);
        labels[i][2]=b?Gaussian(r[6]+r[7],r[4]+r[5]):Gaussian(r[4],r[5]);
        deriv[i][2]=Gaussian(r[6]-r[7],0);
      }
      Gaussian sum;
      for(auto test:{array<int,3>{1,-1,0},array<int,3>{1,0,-1},array<int,3>{2,0,0},array<int,3>{-2,0,0}})
        sum+=evaluate(test[0],test[1],test[2])*3;
      cout<<"case "<<b<<" reflection "<<sign<<" slope "<<sum<<endl;
      both+=sum;
    }
    cout<<"mean "<<both/2<<endl;
  }
}
