#pragma once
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
