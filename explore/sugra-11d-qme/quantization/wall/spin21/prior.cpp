#include "spin.hpp"

// Test K modulo all monomials containing a cyclic degree-two factor.
int main() {
  string name;
  int count, total = 0, types = 0;
  while (cin >> name >> count) {
    Shape sh(name);
    assert(q <= 19 && count > 0);
    kmax = q - 17;
    nspin = count + 3;
    Spin<6> spin;
    Rank rank(nspin);
    for (int i = 0; i < count; i++) {
      string s;
      assert(cin >> s);
      Plan z;
      int n = 0, r = 0;
      size_t sep = s.find('/');
      assert(sep && sep <= 15 && sep % 3 == 0);
      for (int j = 0; j < sep; j += 3) {
        Block b{digit(s[j]), digit(s[j + 1]), digit(s[j + 2])};
        assert(b.r >= 4 && b.r % 2 == 0 && b.f >= 0 && b.f <= 7);
        assert((!b.f && !b.d) || (b.f > 0 && (b.d == 2 || b.d == 3)));
        assert(b.act() <= 10);
        r += b.r;
        n += b.len();
        z.b.push_back(b);
      }
      assert(n == q && r >= 12 && r <= 18 && s.size() == sep + 1 + q);
      int mask = 0;
      for (size_t j = sep + 1; j < s.size(); j++) {
        int a = digit(s[j]);
        assert(0 <= a && a < q);
        mask |= 1 << a;
        z.a.push_back(a);
      }
      assert(mask == (1 << q) - 1);
      vector<int> x(nspin);
      spin.column(sh.eval(z), x);
      assert(rank.push(x));
    }
    assert(rank.rank == count);
    total += count;
    types++;
  }
  assert(cin.eof());
  cout << "Prior projections " << types << " types " << total
       << " independent columns" << endl;
}
