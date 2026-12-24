// Two ordered quotient positions, then the two kinds of marked coefficients.
#include "mixed-six-rank.hpp"
#include <set>
#include <tuple>

namespace overlap {
struct Setup {
  int m,b,D,wx,wy;
  static constexpr int n = 5;
  int tx() const { return b == 2; }
  int ty() const { return b >= 1; }
  template<class F>
  void rec(Word &w, int pos, int len, int index, int deg, F &f) {
    int rem = len-pos;
    if (index < rem+2-b || deg < 0)
      return;
    if (!rem) {
      for (int i=1-tx(); i<=index-1+ty(); i++) {
        int start=max(deg-wy, 2-2*tx());
        int top=min(wx,deg-2+2*ty());
        for (int vx=start; vx<=top; vx++) {
          w[0]=i*16+vx;
          w[1]=(index-i)*16+deg-vx;
          f(w);
        }
      }
      return;
    }
    for (int i=1; i<=index-rem+b-1; i++) {
      for (int v=0; v<=1; v++) {
        w[pos]=i*16+v;
        if (pos>2 && w[pos]<=w[pos-1])
          continue;
        rec(w,pos+1,len,index-i,deg-v,f);
      }
    }
  }
  template<class F> void words(int len,F f) {
    Word w={};
    rec(w,2,len,m,D+len-6,f);
  }
};

struct Basis {
  int n,tx,ty;
  unordered_map<uint64_t,int> idx;
  vector<Word> arr;
  Basis(Setup &s,int len):n(len),tx(s.tx()),ty(s.ty()) {
    s.words(len,[&](const Word &w) { arr.push_back(w); });
    auto degree=[&](const Word &w) {
      return count_if(w.begin()+2,w.begin()+n,
                      [](int v) {return v%16==1;});
    };
    stable_sort(arr.begin(),arr.end(),[&](const Word &x,const Word &y) {
      return degree(x)<degree(y);
    });
    for(int i=0; i<int(arr.size()); i++)
      assert(idx.emplace(key(arr[i],n),i).second);
  }

  void boundary(const Word &w,Col &y) {
    y.clear();
    for(int i=0; i<=n; i++) {
      int a=w[i];
      // Fusion of the two quotient arguments decreases their count.
      for(int j=max(i+1,2); j<=n; j++) {
        int b=w[j], t=i==0 ? tx : i==1 ? ty : 0;
        int v=(2*(a>>4)+2-t)*(b%16) - (2*(b>>4)+2)*(a%16);
        if(!v)
          continue;
        int c=a+b-1;
        Word z=w;
        for(int k=j; k<n; k++)
          z[k]=z[k+1];
        z[i]=c;
        int r=i;
        if(i<2) {
          if(c%16<2-2*t)
            continue;
        } else {
          while(r+1<n && z[r+1]<c) {
            swap(z[r],z[r+1]);
            r++;
          }
          if(r+1<n && z[r+1]==c)
            continue;
        }
        y.emplace_back(idx.at(key(z,n)),(i+j+r)%2 ? -v : v);
      }
    }
  }
};
} // namespace overlap

namespace marked {
struct Setup {
  int m,b,d,cap,cut;
  static constexpr int n = 5;
  // The one distinguished capacity is on B when present.
  bool valid(Word w,int len) const {
    int used=0,free=0;
    for(int i=0; i<len; ++i) {
      int q=max(0,w[i]%16-1);
      used+=q;
      if(!b || i==len-1)
        free=max(free,q);
    }
    return used<=cap && used-free<=cut;
  }
  template<class F>
  void rec(Word &w,int pos,int len,int index,int deg,F &f) {
    int r=len-pos;
    int s=(r<=b);
    if(index<max(0,r-b) || deg<0)
      return;
    if(!r) {
      if(!index && !deg && valid(w,len))
        f(w);
      return;
    }
    int prev=pos ? w[pos-1]+1 : 0;
    for(int i=r==1 ? index : 1-s; i<=index; ++i) {
      for(int t=r==1 ? deg : 0; t<=deg; ++t) {
        int a=1024*s+16*i+t;
        if((!s && t==0 && i<2) || a<prev)
          continue;
        w[pos]=a;
        rec(w,pos+1,len,index-i,deg-t,f);
      }
    }
  }
  template<class F> void words(int len,F f) {
    Word w={};
    rec(w,0,len,m,d+len-n,f);
  }
};
struct Basis {
  int n;
  unordered_map<uint64_t, int> idx;
  vector<Word> arr;
  Basis(Setup &s, int len) : n(len) {
    s.words(len, [&](const Word &w) {
      idx.emplace(key(w, n), arr.size());
      arr.push_back(w);
    });
    assert(arr.size() == idx.size());
    auto degree = [&](const Word &w) {
      return count_if(w.begin(), w.begin() + n,
                      [](int v) { return v % 16 >= 2; });
    };
    stable_sort(arr.begin(), arr.end(), [&](const Word &x, const Word &y) {
      return degree(x) < degree(y);
    });
    for (int i = 0; i < int(arr.size()); i++)
      idx.at(key(arr[i], n)) = i;
  }
  void boundary(const Word &w, Col &y) {
    y.clear();
    for (int i = 0; i <= n; i++) {
      int a = w[i];
      if (a >= 1024)
        break;
      for (int j = i + 1; j <= n; j++) {
        int b = w[j];
        int v = 2 * ((a >> 4) + 1) * (b % 16) -
                (2 * ((b >> 4) % 64) + 2 - (b >> 10)) * (a % 16);
        if (!v)
          continue;
        int t = a + b - 1; // add indices and subtract one z derivative
        Word z = {};
        int r = 0;
        for (int k = 0; k <= n; ++k)
          if (k != i && k != j) {
            if (w[k] == t) {
              r = -1;
              break;
            }
            if (w[k] < t)
              ++r;
            z[k - (k > i) - (k > j) + (w[k] > t)] = w[k];
          }
        if (r == -1)
          continue;
        z[r] = t;
        auto it = idx.find(key(z, n));
        assert(it != idx.end());
        y.emplace_back(it->second, (i + j + r) % 2 ? -v : v);
      }
    }
  }
};

} // namespace marked

int main() {
  init_inv();
  set<tuple<int,int,int>> families;
  cout<<"Overlap m b degree x-cap y-cap middle outgoing incoming"<<endl;
  int count=0;
  for(int m=22;m<=29;m++)
    for(int b=0;b<=2;b++) {
      if(m+b<24 || m+b>29)
        continue;
      int d=16-b;
      overlap::Setup s{m,b,d,(d-1)/2,d/2};
      auto [size,r,t]=ranks<overlap::Basis>(s);
      cout<<m<<' '<<b<<' '<<d<<' '<<s.wx<<' '<<s.wy<<' '
          <<size<<' '<<r<<' '<<t<<endl;
      ++count;
      for(int type : {s.tx(),s.ty()})
        families.emplace(m-1+type,b-type,m+b<=25 ? 2 : 1);
    }
  assert(count==18 && families.size()==12);
  cout<<"Unmarked m b degree cap cut middle outgoing incoming"<<endl;
  count=0;
  for(auto [m,b,cut] : families) {
    for(int d=0;d<=12-b;d++) {
      marked::Setup s{m,b,d,9-b,cut};
      auto [size,r,t]=ranks<marked::Basis>(s);
      cout<<m<<' '<<b<<' '<<d<<' '<<s.cap<<' '<<s.cut<<' '
          <<size<<' '<<r<<' '<<t<<endl;
      ++count;
    }
  }
  assert(count==150);
}
