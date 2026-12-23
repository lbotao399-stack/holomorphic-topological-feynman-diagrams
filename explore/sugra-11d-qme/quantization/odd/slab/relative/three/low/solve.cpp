#include "stream.hpp"

void single(int h, int sec, const string &inputs) {
  bool wide = sec == 11 || sec == 20 || sec == 21 || sec == 110 || sec == 111 ||
              sec == 120 || sec == 121;
  if (h == 7) {
    Stream(h, sec, sec == 121 ? 1350 : 640, sec == 121 ? 500 : 400).run();
    return;
  }
  Stream out(8, sec, 0, wide ? 410 : 320);
  if (sec != 31 && sec != 130)
    out.read(inputs + "/s" + to_string(sec) + ".log");
  if (wide)
    out.limitrow = 17300;
  out.reserve = wide && sec / 10 % 10 >= 2;
  out.run();
}

void joint_incoming() {
  Stream zero(7, 0, 32, 500), one(7, 10, 960, 600), two(7, 20, 940, 420);
  zero.run();
  one.attach(zero);
  gen.seed(721997);
  one.run();
  two.attach(one);
  gen.seed(5883109);
  two.run();
}

// Remove the coefficients multiplying the previous sector. The resulting
// linear combinations still vanish on every preceding test row.
int remove_first(Stream &current) {
  assert(current.outer && !current.K.first);
  current.K.merge();
  Matrix &history = current.K.layers.front().L;
  int n = history.rows(), count = current.outer->K.rows();
  Matrix selected(count, n);
  for (int i = 0; i < count; i++)
    for (int j = 0; j < n; j++)
      selected.a[i][j] = history.a[j][i];
  Matrix kernel(0, 0);
  int used = selected.rank(&kernel).size();
  assert(kernel.rows() + used == n);
  Matrix restricted(kernel.rows(), history.n);
  add_product(restricted, kernel, 0, history, 0);
  for (int i = 0; i < restricted.rows(); i++)
    for (int j = 0; j < count; j++)
      assert(!restricted.a[i][j]);
  history = std::move(restricted);
  current.outer = nullptr;
  return used;
}

void joint_outgoing(const string &path, int r, int lower,
                    const string &report = "") {
  Stream zero(8, 100 * r, 0, 320), one(8, 100 * r + 10, 0, 440);
  zero.read(path + "/s" + to_string(zero.sector) + ".log");
  one.read(path + "/s" + to_string(one.sector) + ".log");
  zero.limitrow = 17000;
  one.limitrow = 16400;
  zero.run();
  one.attach(zero);
  if (r == 1) {
    one.reserve = 1;
    one.margin = 72;
  }
  one.lowerU = lower;
  gen.seed(721997);
  one.run();
  if (report.empty())
    return;
  assert(r == 0 && lower == 1);
  assert(zero.K.rows() == 32 && one.K.rows() == 125);
  int rank = remove_first(one);
  assert(rank == 16 && one.K.rows() == 109);
  Stream alt(8, 11, 0, 410), low(7, 21, 1100, 400), two(8, 21, 0, 460);
  alt.read(path + "/s11.log");
  two.read(path + "/s21.log");
  alt.limitrow = 17300;
  two.limitrow = 16800;
  low.lowerV = two.lowerV = 5;
  alt.watch(one);
  gen.seed(128409311);
  alt.run();
  ofstream out(report);
  auto &P = alt.projection;
  out << P.rows() << " " << P.n << endl;
  for (auto &row : P.a) {
    for (int j = 0; j < P.n; j++) {
      if (j)
        out << " ";
      out << int(row[j]);
    }
    out << endl;
  }
  assert(out);
  gen.seed(71938);
  low.run();
  two.attach(alt);
  gen.seed(381615);
  two.run();
}

void mixed(const string &path, int r, int cut) {
  int s = 100 * r + 11;
  Stream one(8, s, 0, 410), low(7, s + 10, 1100, 400), two(8, s + 10, 0, 460);
  one.read(path + "/s" + to_string(s) + ".log");
  two.read(path + "/s" + to_string(s + 10) + ".log");
  one.limitrow = 17300;
  two.limitrow = 16800;
  low.lowerV = two.lowerV = cut;
  one.run();
  gen.seed(71938);
  low.run();
  two.attach(one);
  gen.seed(381615);
  two.run();
}

int main(int argc, char **argv) {
  assert(argc >= 2);
  string mode = argv[1];
  if (mode == "incoming") {
    joint_incoming();
    return 0;
  }
  if (mode == "alternating") {
    assert(argc == 4);
    joint_outgoing(argv[2], 0, 1, argv[3]);
    return 0;
  }
  assert(argc == 5);
  if (mode == "mixed") {
    mixed(argv[2], atoi(argv[3]), atoi(argv[4]));
    return 0;
  }
  if (mode == "outgoing") {
    joint_outgoing(argv[2], atoi(argv[3]), atoi(argv[4]));
    return 0;
  }
  assert(mode == "single");
  single(atoi(argv[3]), atoi(argv[4]), argv[2]);
}
