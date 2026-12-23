struct Layer {
  int begin, prev;
  Matrix L;
  int end() const { return begin + L.n - prev; }
};
struct History {
  vector<Layer> layers;
  int first = 0;
  void clear(int at) {
    first = at;
    layers.clear();
  }
  int rows() const { return layers.empty() ? 0 : layers.back().L.rows(); }
  void merge() {
    if (layers.size() <= 1)
      return;
    int end = layers.back().end(), m = rows();
    Matrix out(m, end - first);
    auto top = std::move(layers.back());
    layers.pop_back();
    while (true) {
      for (int i = 0; i < m; i++)
        copy(top.L.a[i].begin() + top.prev, top.L.a[i].end(),
             out.a[i].begin() + (top.begin - first));
      if (layers.empty())
        break;
      auto &left = layers.back();
      assert(top.prev == left.L.rows() && top.begin == left.end());
      Matrix product(m, left.L.n);
      add_product(product, top.L, 0, left.L, 0);
      top = {left.begin, left.prev, std::move(product)};
      layers.pop_back();
    }
    assert(!top.prev && top.begin == first);
    layers.push_back({first, 0, std::move(out)});
  }
  void append(int begin, Matrix next) {
    int depth = rows();
    assert(begin == (layers.empty() ? first : layers.back().end()));
    layers.push_back({begin, depth, std::move(next)});
    if (size_t(rows()) * (layers.back().end() - first) <= 35000000)
      merge();
  }
};
