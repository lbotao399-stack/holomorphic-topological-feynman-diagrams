};
int main(int argc, char **argv) {
  Solver s;
  s.init();
  ifstream in(argv[1], ios::binary);
  assert(in);
  W sum = 0;
  U code, coeff, n = 0;
  while (in.read((char *)&code, 8)) {
    in.read((char *)&coeff, 8);
    assert(in && coeff);
    int a[15];
    int u = 0;
    for (int &x : a) {
      x = 2 * (code % 16);
      code /= 16;
      u += x;
      assert(0 < x && x < 15);
    }
    assert(!code && u == 90);
    s.tilt(a);
    s.balance(a);
    double best = 1e5;
    int pos = -1;
    for (int j = 0; j < int(s.plans.size()); ++j) {
      double x = s.trial(s.plans[j]);
      if (x < best)
        best = x, pos = j;
    }
    assert(pos >= 0);
    W y = s.certify(s.plans[pos]);
    assert((~W(0) - sum) / coeff >= y);
    sum += y * coeff;
    ++n;
  }
  assert(in.eof());
  cout << n << " " << U(sum >> 64) << " " << U(sum) << endl;
}
