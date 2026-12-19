// Alternating trace products, four determinants, eight sets of directions.
// The integer and lane bounds are proved in fourth.md.
#ifdef NDEBUG
#error The replay requires assertions
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
constexpr int M = 13;
constexpr int L = 8;
constexpr int P = 19;
using small = int16_t __attribute__((vector_size(16)));
using big = int64_t __attribute__((vector_size(64)));
small det[65536];
int id[1<<22], n, d, r, charge, width;
int c1[M], c2[M];

// Enumerate sorted multisets in reverse lexicographic coordinate order.
int code(const int* x) {
    int h=0;
    if(n<12) {
        for(int j=0;j<d;++j) h+=1<<(2*x[j]);
    } else {
        for(int j=0;j<d;++j) h|=x[j]<<(4*j);
    }
    return h;
}

void multi(int j, int hi, int* x) {
    if(j>=0) {
        for(int i=0;i<=hi;++i) {
            x[j]=i;
            multi(j-1,i,x);
        }
        return;
    }
    if (n<12) {
        // More than three extras in one slot cannot occur.
        bool ok=true;
        for(int a=3;a<d;++a) if(x[a]==x[a-3]) ok=false;
        if(ok) id[code(x)]=width;
    } else {
        do {
            id[code(x)]=width;
        } while(next_permutation(x,x+d));
    }
    ++width;
}

void init() {
    d = 16-n;
    width=0;
    int x[12]={};
    multi(d-1,n-1,x);
    int diag=0;
    for (int i=0;i<n;++i) {
        cin>>c1[i]>>c2[i];
        assert(cin && c1[i]>=0 && c1[i]<3 && c2[i]>=0 && c2[i]<3);
        diag+=c1[i]==c2[i];
    }
    assert(diag<=2);
    for(int z=0;z<L;++z) {
        int p[M][4];
        for(int b=0;b<n;++b) for(int a=0;a<4;++a) {
            cin>>p[b][a];
            assert(cin && abs(p[b][a])<=100);
        }
        for(int i=0;i<n;++i)
        for(int j=0;j<i;++j)
        for(int k=0;k<j;++k)
        for(int l=0;l<k;++l) {
            int v=0;
            int q[4]={l,k,j,i};
            do {
                int t=1;
                for(int a=0;a<4;++a) {
                    t=t*p[q[a]][a]%P;
                    for(int b=0;b<a;++b) if(q[b]>q[a]) t=-t;
                }
                v+=t;
            } while(next_permutation(q,q+4));
            v=(v%P+P+P/2)%P-P/2;
            do {
                int t=v;
                for(int a=0;a<4;++a)
                for(int b=0;b<a;++b) if(q[a]>q[b]) t=-t;
                det[q[0]|q[1]<<4|q[2]<<8|q[3]<<12][z]=t;
            } while(next_permutation(q,q+4));
        }
    }
}

struct Term {
    int row,scale;
    int v[4][4];
    int extra[12]={};
    void read_vols() {
        int m[M]={};
        for(auto& mask:v)
        for(int& j:mask) {
            cin>>j;
            assert(cin && j>=0 && j<n);
            ++m[j];
        }
        int k=0;
        for(int i=0;i<n;++i) {
            assert(m[i]>=1 && m[i]<=4);
            for(int j=1;j<m[i];++j) extra[k++]=i;
        }
        assert(k==d);
    }
};
struct Perm {
    uint8_t y[M];
};
struct Trace {
    const vector<int>& sizes;
    const vector<Term>& terms;
    int start[M]={},end[M]={},orient=1;
    Perm ord{},rev{};
    map<int,vector<Perm>> lists{};
    void gen(int pos,int next,int first,int left,int weight) {
        if (pos==n) {
            lists[weight].push_back(ord);
            if (charge) {
                for(int i=0;i<n;++i) rev.y[i]=ord.y[start[i]+end[i]-i];
                lists[weight*charge*orient].push_back(rev);
            }
            return;
        }
        for(int mask=left;mask;mask&=mask-1) {
            int slot=__builtin_ctz(mask);
            int t=weight;
            if(__builtin_parity(left&((1<<slot)-1))) t=-t;
            ord.y[pos]=slot;
            bool diag=c1[slot]==c2[slot];
            int lo=diag?0:c1[slot],hi=diag?2:c1[slot];
            for(int i=lo;i<=hi;++i) {
                if(next!=-1 && next!=i) continue;
                int j=diag?i:c2[slot],h=first==-1?i:first;
                bool cut=pos==end[pos];
                if(cut && j!=h) continue;
                int val=diag?(i==c1[slot]?2:-1):1;
                gen(pos+1,cut?-1:j,cut?-1:h,left^(1<<slot),t*val);
            }
        }
    }
    void prepare() {
        int p=0;
        orient=n%2?-1:1;
        for(int l:sizes) {
            if ((l*(l-1)/2)%2) orient=-orient;
            for(int i=0;i<l;++i) { start[p+i]=p; end[p+i]=p+l-1; }
            p+=l;
        }
        assert(p==n);
        gen(0,-1,-1,(1<<n)-1,1);
    }
    inline static small tet(const uint8_t* y, const int* x) {
        return det[y[x[0]] | y[x[1]]<<4 | y[x[2]]<<8 | y[x[3]]<<12];
    }
    void run(vector<big>& answers) {
        prepare();
        for (auto& entry:lists) {
            int weight=entry.first;
            const auto& perms=entry.second;
            for (const Term& w:terms) {
                const auto& v=w.v;
                auto x=w.extra;
                big* row=answers.data()+w.row*width;
                int64_t mult=w.scale*weight;
                for(const auto& perm:perms) {
                    const uint8_t* y=perm.y;
                    int index=0;
                    if(n>=12) {
                        index=y[x[0]]|(y[x[1]]<<4);
                        index|=y[x[2]]<<8;
                        if(d==4) index|=y[x[3]]<<12;
                    } else {
                        for(int j=0;j<d;++j) index+=1<<(2*y[x[j]]);
                    }
                    small f=tet(y,v[0])*tet(y,v[1])*tet(y,v[2])*tet(y,v[3]);
                    row[id[index]] += mult * __builtin_convertvector(f,big);
                }
            }
        }
    }
};

int main() {
    int k,ns,nt;
    cin>>n>>k>>charge>>r>>ns>>nt;
    assert(cin && 7<=n && n<=M && k==4 && abs(charge)<=1);
    assert(r>0 && r<=2000 && ns==L && nt>0);
    vector<int> counts(r);
    map<vector<int>,vector<Term>> cases;
    for(int a=0;a<nt;++a) {
        int m;
        Term t{};
        cin>>t.row>>t.scale>>m;
        assert(cin && t.row>=0 && t.row<r && abs(t.scale)==1 && m>0 && m<=n/2);
        vector<int> sizes(m);
        int sum=0;
        for(int& x:sizes) {
            cin>>x;
            assert(cin && x>=2 && x<=n);
            sum+=x;
        }
        ++counts[t.row];
        assert(sum==n && counts[t.row]<=14*(n-1));
        d=16-n;
        t.read_vols();
        cases[sizes].push_back(t);
    }
    init();
    string tail;
    assert(!(cin>>tail));
    assert(1LL*r*width<=7000000);
    vector<big> answers(r*width);
    for(auto& item:cases) {
        Trace tr{item.first,item.second};
        tr.run(answers);
    }
    vector<unsigned char> bytes;
    for(auto x:answers) for(int i=0;i<L;++i) {
        bytes.push_back((x[i]%P+P)%P);
    }
    cout.write((const char*)bytes.data(),bytes.size());
}
