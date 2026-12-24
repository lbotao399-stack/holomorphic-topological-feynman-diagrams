#include "stream.hpp"
#include "projection.hpp"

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

// Test two u slots in primary degree one. Carry the 110 rows with no
// component from 100 until fifty-three additional pivots have appeared.
void primary_two(Stream &one, const string &path, const string &report,
                 const string &steps) {
  assert(one.sector == 110 && !one.outer && one.K.rows() == 109);
  Stream current(8, 120, 0, 410);
  current.read(path + "/s120.log");
  current.limitrow = 17300;
  current.reserve = 1;
  current.watch(one);
  ofstream progress(steps);
  set<Level, greater<Level>> order;
  for (auto &[g, n] : current.all)
    if (g.h() == 8 || g.h() == 9)
      order.insert(level(g));
  gen.seed(128409311);
  for (auto &z : order) {
    current.push(z);
    if (!current.probe)
      continue;
    auto &P = current.projection;
    int gain = P.n - P.rows();
    progress << tag(z, 1, 2, 0) << " " << gain << endl;
    if (gain < 53)
      continue;
    assert(gain == 53 && current.got == 48014 && current.total == 73370);
    ofstream out(report);
    out << P.rows() << " " << P.n << endl;
    for (auto row : P.a) {
      for (int j = 0; j < P.n; j++) {
        if (j)
          out << " ";
        out << int(row[j]);
      }
      out << endl;
    }
    assert(out && progress);
    current.projection = Matrix(0, 0);
    current.carry = Matrix(0, 0);
    current.active = Matrix(0, 0);
    current.probe = nullptr;
  }
  assert(!current.probe);
}

// Give the 100 test the same 109 pure 010 combinations as the other
// tests, followed by the first original combination from 000 and 010.
void cross_primary(Stream &zero, Stream &one, const string &path) {
  assert(one.sector == 10 && !one.K.first && one.outer == &zero &&
         zero.sector == 0);
  one.K.merge();
  auto &base = one.K.layers.front().L;
  assert(base.rows() == 125);
  Matrix together(110, base.n);
  copy_n(base.a.front().begin(), base.n, together.a.back().begin());
  int used = remove_first(one);
  assert(used == 16 && base.rows() == 109);
  for (int i = 0; i < 109; i++)
    copy_n(base.a[i].begin(), base.n, together.a[i].begin());
  base = std::move(together);
  one.outer = &zero;
  Stream ordinary(8, 100, 0, 320), joint(8, 100, 0, 320);
  for (auto *t : {&ordinary, &joint}) {
    t->read(path + "/s100.log");
    t->limitrow = 17000;
    gen.seed(128409311);
    if (t == &joint)
      t->watch(one);
    t->run();
    t->K.merge();
  }
  const auto &P = joint.projection;
  assert(P.rows() == 109 && P.n == 110);
  for (int i = 0; i < P.rows(); i++)
    for (int j = 0; j < P.n; j++)
      assert(P.a[i][j] == (i == j));
  // Ordinary columns no longer used by an ordinary kernel can still
  // occur in a correction. Compare every column retained by both.
  assert(joint.got == ordinary.got && joint.K.first == ordinary.K.first &&
         joint.total == ordinary.total && joint.K.rows() == ordinary.K.rows());
  const auto &A = joint.K.layers.front().L, &B = ordinary.K.layers.front().L;
  assert(A.n == B.n);
  for (int i = 0; i < A.rows(); i++)
    assert(ranges::equal(A.a[i], B.a[i]));
  for (auto &b : ordinary.bases) {
    assert(ordinary.start.at(b) == joint.start.at(b));
    auto it = find_if(joint.bases.begin(), joint.bases.end(),
                      [&](auto &t) { return t == b; });
    assert(it != joint.bases.end() && it->desc.size() == b.desc.size());
    for (size_t j = 0; j < b.desc.size(); j++) {
      auto &x = b.desc[j], &y = it->desc[j];
      assert(x.pat == y.pat && x.masks == y.masks && x.pairs == y.pairs);
    }
  }
  cout << "ordinary " << ordinary.got << " unchanged " << A.rows()
       << " appended " << P.n << " remaining " << P.rows() << " joint "
       << joint.got + P.n - P.rows() << endl;
}

void joint_outgoing(const string &path, int r, int lower,
                    const string &report = "", const string &matched = "",
                    const string &last = "", bool all = false,
                    bool cross = false) {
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
  if (cross) {
    cross_primary(zero, one, path);
    return;
  }
  if (report.empty())
    return;
  if (r == 1) {
    assert(one.K.rows() == 125 && zero.K.rows() == 66 && lower == 1);
    int used = remove_first(one);
    assert(used == 16 && one.K.rows() == 109);
    primary_two(one, path, report, matched);
    return;
  }
  assert(r == 0 && lower == 1);
  assert(zero.K.rows() == 32 && one.K.rows() == 125);
  int rank = remove_first(one);
  assert(rank == 16 && one.K.rows() == 109);
  Matrix alternating(0, 0);
  {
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
    alternating = std::move(alt.projection);
  }
  if (matched.empty())
    return;
  Stream all_u(8, 20, 0, 470);
  all_u.read(path + "/s20.log");
  all_u.limitrow = 16700;
  all_u.attach(one);
  gen.seed(713381);
  all_u.run();
  assert(all_u.outer && !all_u.K.first && alternating.n == one.K.rows());
  all_u.K.merge();
  const auto &active = all_u.K.layers.front().L;
  ofstream out(matched);
  out << active.rows() << " " << alternating.n << endl;
  for (auto row : active.a) {
    for (int i = 0; i < alternating.n; i++) {
      if (i)
        out << " ";
      out << int(row[i]);
    }
    out << endl;
  }
  assert(out);
  if (!last.empty()) {
    ofstream proof(last);
    project_three(all_u, alternating, proof, all);
    assert(proof);
  }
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
  if (mode == "highest" || mode == "quotient") {
    assert(argc == 6);
    joint_outgoing(argv[2], 0, 1, argv[3], argv[4], argv[5],
                   mode == "quotient");
    return 0;
  }
  if (mode == "crossing") {
    assert(argc == 3);
    joint_outgoing(argv[2], 0, 1, "", "", "", false, true);
    return 0;
  }
  if (mode == "extended") {
    assert(argc == 5);
    joint_outgoing(argv[2], 1, 1, argv[3], argv[4]);
    return 0;
  }
  if (mode == "coupled") {
    assert(argc == 5);
    joint_outgoing(argv[2], 0, 1, argv[3], argv[4]);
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
