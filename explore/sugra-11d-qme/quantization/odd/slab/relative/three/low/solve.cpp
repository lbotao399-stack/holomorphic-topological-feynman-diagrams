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

void joint_outgoing(const string &path, int r, int lower) {
  Stream zero(8, 100 * r, 0, 320), one(8, 100 * r + 10, 0, 440);
  zero.read(path + "/s" + to_string(zero.sector) + ".log");
  one.read(path + "/s" + to_string(one.sector) + ".log");
  zero.limitrow = 17000;
  one.limitrow = 16400;
  zero.run();
  one.attach(zero);
  one.lowerU = lower;
  gen.seed(721997);
  one.run();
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
