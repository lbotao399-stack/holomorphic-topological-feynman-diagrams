#include "stream.hpp"
void output(Stream &t) {
  int sec = t.sector;
  t.K.merge();
  assert(t.K.rows() > 0);
  auto &L = t.K.layers.front().L;
  ofstream f("kernel" + to_string(sec) + ".bin", ios::binary);
  auto write = [&](int n) { f.write((const char *)&n, sizeof(n)); };
  write(L.n);
  write(L.rows());
  write(t.bases.size());
  for (auto &b : t.bases) {
    write(b.r);
    write(b.p);
    write(b.q);
    write(b.h());
    for (int x : b.x)
      write(x);
    write(b.desc.size());
    write(t.start.at(b) - t.K.first);
    f.write((const char *)b.desc.data(), sizeof(Descriptor) * b.desc.size());
  }
  for (auto &a : L.a)
    f.write((const char *)a.data(), L.n);
  f.close();
  assert(f.good());
}

#include "archive.hpp"
void restore(Stream &t) {
  Archive a;
  a.read("kernel" + to_string(t.sector) + ".bin");
  t.bases = std::move(a.bases);
  t.start = std::move(a.start);
  t.total = a.K.n;
  t.K.append(0, std::move(a.K));
  for (auto &[g, d] : t.all)
    if (g.h() == 8)
      t.target += d;
  for (auto &[g, d] : t.incoming)
    t.target -= d;
  ifstream in("base" + to_string(t.sector) + ".log");
  int sec, rank, h, fresh, acc;
  string tmp, group;
  while (in >> tmp >> h >> tmp >> sec >> tmp >> group >> tmp >> fresh >> tmp >>
         rank >> tmp >> acc) {
    assert(sec == t.sector && h == 8);
    t.got += rank;
    assert(t.got == acc);
  }
  assert(in.eof());
  cerr << "restored " << t.sector << " got " << t.got << " target " << t.target
       << " kept " << t.K.rows() << endl;
}
int main(int argc, char **argv) {
  assert(argc >= 2);
  int sec = atoi(argv[1]);
  assert(sec == 1 || sec == 101);
  Stream low(8, sec, 0, 440);
  low.margin = 24;
  low.limitrow = 9500;
  low.read("u" + to_string(sec) + ".log");
  if (argc == 2) {
    low.run();
    output(low);
    return 0;
  }
  int highsec = atoi(argv[2]);
  assert(highsec == sec + 1 || highsec == sec + 10);
  int cut = argc > 3 ? atoi(argv[3]) : 0;
  restore(low);
  Stream high(8, highsec, 0, 440);
  high.margin = 24;
  high.limitrow = 10500;
  high.read("u" + to_string(highsec) + ".log");
  high.attach(low);
  gen.seed(155234);
  set<Level, greater<Level>> order;
  for (auto &[g, d] : high.all)
    if (g.h() >= 8)
      order.insert(level(g));
  for (auto &z : order) {
    if (get<0>(z) < cut)
      break;
    high.push(z);
  }
  if (high.K.rows()) output(high);
  cerr << "joint " << sec << " to " << highsec << " excess >= " << cut
       << " unfilled " << high.target - high.got << " at " << high.dim
       << " rank " << high.got << endl;
}
