// Input, minors and affine currents adapted from ../../order-five/marked_reconstruct.cpp.
// Use signed overflow instrumentation (see calculate.py).
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Int = long long;
using Wide = __int128;
using Nine = array<int, 9>;
struct Term {
  array<int, 4> j;
  array<int, 4> h;
  int sign;
};
struct Pair {
  int a, b;
  bool right = false;
};
struct Product {
  int left, right;
  Int coefficient;
};
struct Evaluation {
  array<int, 4> j;
  int sign;
  vector<Product> products;
};
const int qsize = 15;
struct Graph {
  array<array<int, 4>, 9> c;
  array<array<Int, 5>, 18> offset;
  static constexpr int nx = 70;
  using Fibre = array<Int,nx>;
  using Bare = array<Wide,nx>;
  using Marks = array<array<Int,qsize>,10>;
  int mul[qsize][qsize];
  array<Fibre,nx> moments;
  struct Incoming { int edge, sign; array<array<Int,5>,2> correction; };
  array<array<Incoming,2>,10> incoming;
  vector<array<Int,55>> channels;
  array<array<int, 5>, 5> symmetric{};
  vector<array<int, 4>> bases;
  struct Cofactor {
    int i, j, k;
    array<int, 9> minor;
  };
  vector<Cofactor> cofactors;
  vector<Pair> pairs;
  vector<Evaluation> terms;
  int orientation;
  Graph() {
    for (auto &e : c)
      for (auto &v : e)
        cin >> v;
    for (auto &row : offset)
      for (auto &v : row)
        cin >> v;
    cin >> orientation;
    int t = 0;
    for (int i = 0; i < 5; i++)
      for (int j = i; j < 5; j++)
        symmetric[i][j] = symmetric[j][i] = t++;
    for(auto &row: mul) for(int &i : row) cin >> i;
    for(auto &row : moments) for(Int &v : row) cin >> v;
    auto minor = [&](array<int, 4> cols) {
      array<int, 4> p{0, 1, 2, 3};
      int total = 0;
      do {
        int value = 1;
        for (int i = 0; i < 4; i++) {
          value *= c[cols[i]][p[i]];
          for (int j = 0; j < i; j++)
            if (p[j] > p[i])
              value = -value;
        }
        total += value;
      } while (next_permutation(p.begin(), p.end()));
      if (total < -1 || total > 1)
        throw runtime_error("non-unimodular cycle minor");
      return total;
    };
    for (int i = 0; i < 9; i++)
      for (int j = i + 1; j < 9; j++)
        for (int k = j + 1; k < 9; k++) {
          Cofactor cof{i, j, k};
          for (int e = 0; e < 9; e++)
            cof.minor[e] = minor({e, i, j, k});
          cofactors.push_back(cof);
          for (int l = k + 1; l < 9; l++)
            if (minor({i, j, k, l}))
              bases.push_back({i, j, k, l});
        }
    map<pair<int, int>, int> cache;
    auto pair_id = [&](int a, int b, bool right) {
      if (a > b)
        swap(a, b);
      auto [it, fresh] = cache.emplace(make_pair(a, b), pairs.size());
      if (fresh)
        pairs.push_back({a, b});
      pairs[it->second].right |= right;
      return it->second;
    };
    int n;
    cin >> n;
    for (int e = 0; e < n; e++) {
      Term raw;
      for (auto &i : raw.j)
        cin >> i;
      for (auto &i : raw.h)
        cin >> i;
      cin >> raw.sign;
      Evaluation term{raw.j, raw.sign};
      for (int m = 0; m < 16; m++) {
        Int c0;
        cin >> c0;
        if (!c0)
          continue;
        int indices[4];
        for (int k = 0; k < 4; k++)
          indices[k] = 2 * raw.h[k] + ((m >> k) & 1);
        term.products.push_back({pair_id(indices[0], indices[1], false),
                                 pair_id(indices[2], indices[3], true), c0});
      }
      terms.push_back(term);
    }
    for (auto &vertex : incoming)
      for (auto &half : vertex) {
        cin >> half.edge >> half.sign;
        for (auto &component : half.correction)
          for (auto &v : component)
            cin >> v;
      }
    int nc; cin >> nc;
    channels.resize(nc);
    for (auto &channel : channels)
      for (auto &v : channel) cin >> v;
    if (!cin)
      throw runtime_error("incomplete graph inputs");
  }
  Bare value(Nine r, Marks *out=nullptr) const {
    Int U = 0;
    for (auto t : bases)
      U += r[t[0]] * r[t[1]] * r[t[2]] * r[t[3]];
    Int D[9][9]{};
    for (auto &cof : cofactors) {
      int m = r[cof.i] * r[cof.j] * r[cof.k];
      for (int e = 0; e < 9; e++)
        if (cof.minor[e])
          for (int f = 0; f < 9; f++)
            D[e][f] += m * cof.minor[e] * cof.minor[f];
    }
    array<array<Int, 5>, 18> h{};
    Int largest = 0;
    for (int i = 0; i < 9; i++)
      for (int k = 0; k < 2; k++)
        for (int t = 0; t < 5; t++) {
          auto &z = h[2 * i + k][t];
          z = U * offset[2 * i + k][t];
          for (int j = 0; j < 9; j++)
            z -= D[i][j] * r[j] * offset[2 * j + k][t];
          largest = max(largest, abs(z));
        }

    if (largest > 1000000)
      throw runtime_error("horizontal coefficient out of 64-bit range");
    vector<array<Int, qsize>> q(pairs.size());
    for (size_t n=0; n<pairs.size(); n++) {
      auto &pair=pairs[n];
      for (int i=0; i<5; i++)
        for (int j=0; j<5; j++)
          q[n][symmetric[i][j]] += h[pair.a][i]*h[pair.b][j];
    }
    if (out) {
      if (U!=1) throw runtime_error("non-basis sample");
      Marks marked{};
    for (int v=0; v<10; v++) {
      Int current[2][2][5]{};
      for (int half=0; half<2; half++) {
        auto &input=incoming[v][half];
        for (int k=0; k<2; k++)
          for (int i=0; i<5; i++) {
            current[half][k][i]=U*input.correction[k][i];
            if (input.edge>=0)
              current[half][k][i]+=input.sign*h[2*input.edge+k][i];
          }
      }
      array<Wide,qsize> numerator{};
      for (int i=0;i<5;i++)
        for (int j=0;j<5;j++)
          numerator[symmetric[i][j]] += Wide(current[0][0][i])*current[1][1][j]
                                     - Wide(current[0][1][i])*current[1][0][j];
      for(int i=0;i<qsize;i++) {
        if(numerator[i]%U) throw runtime_error("vertex exterior minor lacks one Kirchhoff factor");
        Wide value=numerator[i]/U;
        if(value < INT64_MIN || value > INT64_MAX) throw overflow_error("vertex numerator");
        marked[v][i]=Int(value);
      }
    }
      *out = marked;
      return {};
    }
    // The Pfaffian with every splitting monomial retained separately.
    Bare result{};
    for(const auto &term: terms) {
      const auto [a,b,c,d] = term.j;
      Int haf = D[a][b]*D[c][d]+D[a][c]*D[b][d]+D[a][d]*D[b][c];
      if(!haf) continue;
      for(const auto &p : term.products) {
        const Wide scalar = Wide(term.sign)*haf*p.coefficient;
        for(int i=0;i<qsize;i++) if(q[p.left][i])
          for(int j=0;j<qsize;j++) if(q[p.right][j])
            result[mul[i][j]]+=scalar*q[p.left][i]*q[p.right][j];
      }
    }
    Wide divisor=Wide(r[8])*U*U*U;
    for(Wide &v : result) {
      if(v%divisor) throw runtime_error("pole at a regular point");
      v = orientation*(v/divisor);
    }
    return result;
  }

  // Resistance indices encode R0,...,R7 in base 5. The fixed total
  // degree recovers the ninth power, with no carries in either product.
  int encode(const Nine &powers) const {
    int code=0;
    for(int i=0;i<8;i++) code=5*code+powers[i];
    return code;
  }
  static int last(int code, int degree) {
    while(code) {degree-=code%5;code/=5;}
    return degree;
  }

  vector<pair<int,Fibre>> bare() const {
    constexpr int size=6561;
    vector<Bare> grid(size);
    for(int k=0;k<size;k++) {
      Nine r{}; r[8]=1;
      int n=k;
      for(int i=7;i>=0;i--){r[i]=1+n%3;n/=3;}
      grid[k]=value(r);
    }
    for(int s=1;s<size;s*=3)
      for(int a=0;a<size;a+=3*s)
        for(int i=a;i<a+s;i++)
          for(int j=0;j<nx;j++) {
            auto &x=grid[i][j],&y=grid[i+s][j],&z=grid[i+2*s][j];
            if((x+z)%2)throw runtime_error("nonintegral interpolation");
            z=(x+z)/2-y;
            y=y-x-3*z;
            x=x-y-z;
          }
    vector<pair<int,Fibre>> result;
    for(int k=0;k<size;k++) {
      if(grid[k]==Bare{})continue;
      Nine powers{};
      int n=k;
      for(int i=7;i>=0;i--){powers[i]=n%3;n/=3;}
      int code=encode(powers);
      if(last(code,9)<0 || last(code,9)>2)throw runtime_error("bare degree");
      Fibre coeff{};
      for(int i=0;i<nx;i++) {
        Wide v=grid[k][i];
        if(v<INT64_MIN || v>INT64_MAX)throw overflow_error("bare coefficient");
        coeff[i]=Int(v);
      }
      result.emplace_back(code,coeff);
    }
    return result;
  }

  void compute() const {
    auto raw=bare();
    vector<pair<int,Marks>> vertex;
    for(auto basis : bases) {
      Nine r{};
      for(auto i : basis)r[i]=1;
      Marks marks;
      value(r,&marks);
      vertex.emplace_back(encode(r),marks);
    }
    for(const auto &channel: channels) {
      map<int,Fibre> inserted;
      int p=0;
      for(int v=0;v<10;v++)
        for(int w=v;w<10;w++) {
          auto weight=channel[p++];
          if(!weight)continue;
          for(auto &[i,m] : vertex) for(auto &[j,n] : vertex) {
            auto &f=inserted[i+j];
            for(int a=0;a<qsize;a++) if(m[v][a])
              for(int b=0;b<qsize;b++) if(n[w][b])
                f[mul[a][b]]+=weight*m[v][a]*n[w][b];
          }
        }
      vector<Int> result(390625);
      for(auto &[k,f]:inserted) {
        if(f==Fibre{})continue;
        Fibre weighted{};
        for(int i=0;i<nx;i++)for(int j=0;j<nx;j++)
          weighted[i]+=moments[i][j]*f[j];
        for(auto &[r,h]:raw) {
          Int sum=0;
          for(int i=0;i<nx;i++)sum+=h[i]*weighted[i];
          result[k+r]+=sum;
        }
      }
      for(int i=0;i<390625;i++) if(result[i]) {
        if(last(i,17)<0||last(i,17)>4)throw runtime_error("product degree");
        cout<<i<<' '<<result[i]<<' ';
      }
      cout<<'\n';
    }
  }
};

int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  Graph g;
  g.compute();
}
