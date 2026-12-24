#pragma once
#ifndef PROJECTED_TEST
#include "stream.hpp"
#endif
template <typename S> void output(S &t) {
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

struct Archive {
  vector<Basis> bases;
  map<Shape, int> start;
  Matrix K{0, 0};
  void read(string filename, int parent = 0) {
    ifstream f(filename, ios::binary);
    assert(f.good());
    auto get = [&]() {
      int n;
      f.read((char *)&n, sizeof(n));
      assert(f.good());
      return n;
    };
    int n = get(), m = get(), nb = get();
    K = Matrix(m, n);
    int cursor = parent;
    for (int i = 0; i < nb; i++) {
      Shape s{get(), get(), get(), {}};
      int h = get();
      while (h--)
        s.x.push_back(get());
      Basis &b = bases.emplace_back(s);
      int count = get();
      start[s] = get();
      assert(start[s] == cursor);
      cursor += count;
      b.desc.resize(count);
      f.read((char *)b.desc.data(), sizeof(Descriptor) * count);
      b.actions.clear();
    }
    assert(cursor == n);
    for (auto &a : K.a)
      f.read((char *)a.data(), n);
    assert(f.good());
  }
};
