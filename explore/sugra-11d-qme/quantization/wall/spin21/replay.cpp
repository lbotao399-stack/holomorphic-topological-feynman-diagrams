#include "spin.hpp"

#include "octics.hpp"

#include "eighteen.hpp"

#include "fourteen.hpp"
void permcheck(vector<int> v, int n) {
  sort(v.begin(), v.end());
  assert(v.size() == n);
  for (int i = 0; i < n; i++)
    assert(v[i] == i);
}

Plan parse(bool first) {
  string s;
  assert(cin >> s);
  Plan z;
  int l = 0, r = 0, n = 0, sig = 0;
  int pos = int(s.find('/'));
  assert(pos > 0 && pos % 3 == 0 && pos <= 15);
  for (; l < pos; l += 3) {
    Block b{digit(s[l]), digit(s[l + 1]), digit(s[l + 2])};
    assert(b.r >= 4 && b.r <= 20 && !(b.r % 2) && b.f >= 0 && b.f <= 5);
    assert((!b.f && !b.d) || (b.f > 0 && (b.d == 2 || b.d == 3)));
    r += b.r;
    n += b.len();
    sig = sig * 10 + b.r;
    z.b.push_back(b);
  }
  assert(n == q && (r == 18 || r == 20 || (!first && r == 16)));
  if (r == 16)
    assert(D.count(sig) && (!nt || sig != 4444));
  for (int i = l + 1; i < s.size(); i++)
    z.a.push_back(digit(s[i]));
  permcheck(z.a, n);
  return z;
}

template <int dim> void replay(string name) {
  Shape sh(name);
  int extra, k, m, d, lift, rel, h, nh, nm, ns;
  assert(cin >> extra >> k >> m >> d >> lift >> rel >> h);
  for (int &u : width)
    assert(cin >> u);
  assert(cin >> nh >> nm >> ns);
  kmax = q - 17;
  nspin = k ? k + 2 : 0;
  assert(extra >= 0 && extra <= min(nspin, 24));
  Broader<dim> spin(extra);
  nd = d ? d + 2 : 0;
  nt = m ? m + 2 : 0;
  assert(nd <= MG && nt <= TG);
  cap = 0;
  int nrows = nspin;
  for (int i = 0; i < 5; i++) {
    if (width[i])
      width[i] += 2;
    cap = max(cap, width[i]);
    assert(cap <= M);
    offsets[i] = nrows;
    nrows += width[i];
  }
  labels.clear();
  polynomials.clear();
  joint.clear();
  initial.clear();
  polys.clear();
  results.clear();
  Rank first(nrows), firstk(nspin);
  for (int i = 0; i < nh; i++) {
    Plan z = parse(true);
    auto t = sh.eval(z);
    vector<int> v(nrows);
    spin.column(t, v);
    addhigh(t, v);
    vector<int> u(v.begin(), v.begin() + nspin);
    firstk.push(u);
    first.push(v);
  }
  int rh = first.rank - firstk.rank;
  Rank midrank(nspin + nd + nt), mk(nspin);
  for (int i = 0; i < nm; i++) {
    Plan z = parse(false);
    auto t = sh.eval(z);
    vector<int> v(nspin + nd + nt);
    spin.column(t, v);
    addmid(t, v);
    vector<int> u(v.begin(), v.begin() + nspin);
    mk.push(u);
    assert(midrank.push(v));
  }
  int base = mk.rank;
  for (int i = 0; i < ns; i++) {
    string s;
    assert(cin >> s);
    assert(s.size() > 7 && s[6] == '/');
    Sup u{digit(s[0]), digit(s[1]), digit(s[2]), digit(s[3]), digit(s[4]), {}};
    assert(u.f >= 1 && u.f <= q - 14 && (u.v ? u.f < q - 14 : u.f == q - 14));
    assert(2 <= u.u && u.u <= 3 && (!u.v || u.v == 2 || u.v == 3));
    assert(0 <= u.t && u.t <= 4 - u.u && 0 <= u.h && u.h <= 4 - u.v &&
           (!u.h || u.v));
    for (int j = 7; j < s.size(); j++)
      u.perm.push_back(digit(s[j]));
    int tail = q - 14 + u.u + u.v + u.t + u.h;
    permcheck(u.perm, tail);
    for (int j = 0; j < sh.ht.size(); j++)
      if (sh.ht[j] > 1)
        assert(sh.base[j] + sh.ht[j] <= tail);
    assert(u.apply(sh, spin, mk, digit(s[5])));
  }
  int rm = midrank.rank + mk.rank - base;
  cout << name << " high " << rh << "/" << h << " cyclic " << midrank.rank
       << " extra " << mk.rank - base << " rank " << rm << "/"
       << k + d + m - lift - rel << " K " << base << "+" << mk.rank - base
       << "/" << k << endl;
  assert(rh == h && rm == k + d + m - lift - rel);
  assert(midrank.rank == nm && mk.rank == base + ns);
  assert(q != 17 || base == k);
}
int main(int argc, char **argv) {
  assert(argc == 3);
  init();
  load(argv[1]);
  load14(argv[2]);
  string name;
  int d;
  while (cin >> name >> d) {
    assert(d == 6 || d == 8);
    if (d == 6)
      replay<6>(name);
    else
      replay<8>(name);
  }
  assert(cin.eof());
}
