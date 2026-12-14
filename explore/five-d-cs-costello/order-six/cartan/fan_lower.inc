static_assert(sizeof(U) == 8);
int endian = 1;
assert(*reinterpret_cast<char *>(&endian));
std::ifstream in(argv[1], std::ios::binary);
assert(in);
U m, nterms;
in.read((char *)&m, 8);
in.read((char *)&nterms, 8);
assert(in && m == 104965 && (nterms == 56 || nterms == 41));
using Term = std::pair<U, U>;
std::vector<Term> first(m), second(nterms);
for (auto *w : {&first, &second})
  for (auto &[index, value] : *w) {
    in.read((char *)&index, 8);
    in.read((char *)&value, 8);
    assert(in && value > 0);
  }
assert(in.peek() == EOF);
std::vector<Term> all;
all.reserve(m * nterms);
for (const auto &[i, x] : first)
  for (const auto &[j, y] : second) {
    assert(~U(0) / x >= y);
    all.emplace_back(i + j, x * y);
  }
std::sort(all.begin(), all.end());
mpz_class sum = 0;
U count = 0, bad = 0;
for (size_t i = 0; i < all.size();) {
  U code = all[i].first, coeff = 0;
  while (i < all.size() && all[i].first == code) {
    assert(~U(0) - coeff >= all[i].second);
    coeff += all[i++].second;
  }
  int a[15], check = 0;
  for (int &x : a) {
    x = 2 * (code % 16);
    code /= 16;
    check += x;
    assert(x > 0 && x < 15);
  }
  assert(!code && check == 90);
  Trial trial;
  if (!propose(a, trial) || !verify(a, coeff, trial, sum))
    ++bad;
  ++count;
}
std::cout << count << " " << bad << " " << sum << std::endl;
}
