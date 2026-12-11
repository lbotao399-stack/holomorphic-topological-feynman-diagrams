// Complete original defining-trace tensors, before any momentum evaluation.
// Nine nonzero external trace types; all four inputs remain arbitrary traceless matrices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Tensor = array<array<long long, 10>, 9>; // rank powers -1 through 8
const int words[6][3] = {{1,2,3},{1,3,2},{2,1,3},{2,3,1},{3,1,2},{3,2,1}};
int trace_id(vector<vector<int>> faces) {
  for (auto &face : faces) {
    if (face.size() == 1) return -1;
    auto first = min_element(face.begin(), face.end());
    rotate(face.begin(), first, face.end());
  }
  sort(faces.begin(), faces.end());
  if (faces.size() == 1) {
    assert(faces[0].size() == 4 && faces[0][0] == 0);
    for (int i=0; i<6; i++)
      if (equal(faces[0].begin()+1, faces[0].end(), words[i])) return i;
  }
  if (faces.size() == 2) {
    assert(faces[0].size()==2 && faces[1].size()==2 && faces[0][0]==0);
    return 5 + faces[0][1];
  }
  throw runtime_error("invalid four-input trace partition");
}
struct Graph {
  int nv, ne, nh, orientation;
  vector<pair<int,int>> edges;
  vector<array<int,3>> local;
  vector<int> pairing;
  vector<pair<int,int>> pairs;
  explicit Graph(int vertices, int edgecount):nv(vertices),ne(edgecount),nh(4+2*edgecount) {
    vector<vector<int>> slots(nv);
    for(int v=nv-4;v<nv;v++) slots[v].push_back(v-(nv-4));
    for(int e=0;e<ne;e++) {
      int a,b;cin>>a>>b;
      edges.push_back({a,b});
      slots[a].push_back(4+2*e);slots[b].push_back(5+2*e);
    }
    vector<int> ordered;
    for(auto row:slots) {
      if(row.size()!=3) throw runtime_error("noncubic original vertex");
      local.push_back({row[0],row[1],row[2]});
      for(int h:row) ordered.push_back(h);
    }
    orientation=1;
    for(int i=0;i<nh;i++) for(int j=i+1;j<nh;j++) if(ordered[i]>ordered[j]) orientation=-orientation;
    pairing.resize(nh);iota(pairing.begin(),pairing.end(),0);
    for(int e=0;e<ne;e++) swap(pairing[4+2*e],pairing[5+2*e]);
    for(int a=0;a<nv;a++) for(int b=a+1;b<nv;b++) pairs.push_back({a,b});
  }
  pair<int,int> boundary(const vector<int> &cyclic,const vector<int> &alpha) const {
    uint64_t unseen=(uint64_t(1)<<nh)-1;
    vector<vector<int>> faces;
    int rank=0;
    while(unseen) {
      int start=__builtin_ctzll(unseen),i=start;
      vector<int> word;
      do {
        unseen^=uint64_t(1)<<i;
        if(i<4) word.push_back(i);
        i=cyclic[alpha[i]];
      } while(i!=start);
      if(word.empty()) rank++; else faces.push_back(word);
    }
    return {trace_id(faces),rank};
  }
  pair<int,int> union_find(unsigned bits, int scalar_edge = -1) const {
    vector<int> parent(2*nh);iota(parent.begin(),parent.end(),0);
    auto root=[&](int x) {while(x!=parent[x]) {parent[x]=parent[parent[x]];x=parent[x];}return x;};
    auto join=[&](int x,int y) {parent[root(x)]=root(y);};
    for(int e=0;e<ne;e++) {
      int a=4+2*e,b=a+1;
      if(e==scalar_edge) {join(2*a,2*a+1);join(2*b,2*b+1);}
      else {join(2*a,2*b+1);join(2*a+1,2*b);}
    }
    for(int v=0;v<nv;v++) {
      auto row=local[v];if(bits>>v&1) swap(row[1],row[2]);
      for(int j=0;j<3;j++) join(2*row[j]+1,2*row[(j+1)%3]);
    }
    vector<int> roots;
    for(int i=0;i<2*nh;i++) roots.push_back(root(i));
    sort(roots.begin(),roots.end());roots.erase(unique(roots.begin(),roots.end()),roots.end());
    vector<int> external;
    for(int i=0;i<8;i++) external.push_back(root(i));
    sort(external.begin(),external.end());external.erase(unique(external.begin(),external.end()),external.end());
    int rank=roots.size()-external.size();
    vector<vector<int>> faces;
    unsigned unseen=15;
    while(unseen) {
      int start=__builtin_ctz(unseen),i=start;
      vector<int> word;
      do {
        unseen^=1u<<i;word.push_back(i);
        int next=-1;
        for(int j=0;j<4;j++) if(root(2*i+1)==root(2*j)) {assert(next<0);next=j;}
        assert(next>=0);i=next;
      } while(i!=start);
      faces.push_back(word);
    }
    return {trace_id(faces),rank};
  }
  vector<Tensor> calculate(bool decorated,bool independent) const {
    vector<Tensor> result(decorated ? 1+pairs.size() : 1);
    vector<int> cyclic(nh);
    for(unsigned bits=0;bits<(1u<<nv);bits++) {
      int sign=orientation*((__builtin_popcount(bits)&1)?-1:1);
      for(int v=0;v<nv;v++) {
        auto row=local[v];if(bits>>v&1) swap(row[1],row[2]);
        for(int j=0;j<3;j++) cyclic[row[j]]=row[(j+1)%3];
      }
      auto [trace,rank]=boundary(cyclic,pairing);
      if(independent && union_find(bits)!=make_pair(trace,rank)) throw runtime_error("fundamental-index and boundary methods disagree");
      if(trace>=0) result[0][trace][rank+1]+=sign;
      if(!decorated) continue;
      for(size_t p=0;p<pairs.size();p++) {
        auto [a,b]=pairs[p];
        int factor=((bits>>a&1)==(bits>>b&1))?sign:-sign;
        if(trace>=0) result[p+1][trace][rank+1]+=factor;
        for(int e=0;e<ne;e++) if((edges[e].first==a && edges[e].second==b)||(edges[e].first==b && edges[e].second==a)) {
          auto alpha=pairing;alpha[4+2*e]=4+2*e;alpha[5+2*e]=5+2*e;
          auto [tr,rk]=boundary(cyclic,alpha);
          if(independent && union_find(bits,e)!=make_pair(tr,rk)) throw runtime_error("scalar pairing fundamental-index check failed");
          if(tr>=0) result[p+1][tr][rk]-=factor; // exact scalar term -1/N
        }
      }
    }
    return result;
  }
};
int main() {
  int count;cin>>count;
  for(int index=0;index<count;index++) {
    int nv,ne,decorated,independent;cin>>nv>>ne>>decorated>>independent;
    Graph graph(nv,ne);
    auto tensors=graph.calculate(decorated,independent);
    cout<<index;
    for(auto &tensor:tensors) for(auto &word:tensor) for(auto coefficient:word) cout<<' '<<coefficient;
    cout<<'\n';
  }
}
