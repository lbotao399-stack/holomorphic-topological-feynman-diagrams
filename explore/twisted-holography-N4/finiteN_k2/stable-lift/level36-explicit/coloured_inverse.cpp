// Exact coefficients of G^+_Y(2) / G^-_A(18) for every coloured permutation.
// Compile with g++ -O3 -std=c++17 coloured_inverse.cpp -lgmpxx -lgmp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <string>
#ifdef NDEBUG
#error "The recurrence requires active assertions."
#endif
#include <gmpxx.h>
using Key = std::uint64_t;
using Code = unsigned;
using Integer = mpz_class;
constexpr int k = 18;
constexpr unsigned cap = 1u << (k+1);
int length_of[cap], weight[cap];
Code least[cap];
Key packed[cap];

struct Cycles {
    int count = 0;
    std::array<Code,k> words{};
    Key key(Code first=0) const {
        Key z = packed[first];
        for (int i=0; i<count; ++i)
            z = (z << (2*length_of[words[i]])) + packed[words[i]];
        return z;
    }
    void insert(Code c) {
        int i = count++;
        while (i && words[i-1] > c) { words[i] = words[i-1]; --i; }
        words[i] = c;
    }
    void remove(int i) {
        for (++i; i<count; ++i) words[i-1] = words[i];
        --count;
    }
};

std::vector<Cycles> groups[11][10];

void prepare() {
    std::vector<Code> necklaces;
    for (Code c=2; c<cap; ++c) {
        int n = 31-__builtin_clz(c);
        length_of[c] = n;
        weight[c] = __builtin_popcount(c)-1;
        Code high = 1u<<n, r = c-high;
        least[c] = c;
        for (int j=0;j<n;++j) {
            least[c] = std::min(least[c],high+r);
            packed[c] = (packed[c]<<2) + 2*(r>>(n-1));
            r = ((r<<1)&(high-1)) | (r>>(n-1));
        }
        packed[c] |= 1;
        if (least[c] == c) necklaces.push_back(c);
    }
    groups[0][0].push_back(Cycles{});
    for (int n=1; n<=k; ++n)
        for (int h=0; h<=std::min(n,9); ++h) {
            int y = n-h;
            if (y>10) continue;
            auto &g=groups[y][h];
            for (Code c:necklaces) {
                if (length_of[c]>n) break;
                int a = weight[c], b=length_of[c]-a;
                if (h<a || y<b) continue;
                for (const Cycles &base:groups[y-b][h-a]) {
                    if (base.count && base.words[base.count-1]>c) continue;
                    g.push_back(base);
                    g.back().words[g.back().count++] = c;
                }
            }
        }
}

using Index = std::unordered_map<Key,int>;
struct Table {
    Index id;
    std::vector<Integer> values;
    Integer denominator = 1;
    void init(int y,int h) {
        const auto &g=groups[y][h];
        id.reserve(g.size());
        values.resize(g.size());
        for (int i=0; i<int(g.size()); ++i) {
            auto result = id.emplace(g[i].key(),i);
            assert(result.second);
        }
    }
    void save(std::ostream &stream,int y,int h) const {
        stream << y << ' ' << h << ' ' << denominator << ' ' << values.size() << '\n';
        for (size_t i=0; i<values.size(); ++i)
            stream << groups[y][h][i].key() << ' ' << values[i] << '\n';
    }
};

struct Star {
    int base, output, raised;
    std::array<int,k-1> neighbour{};
    unsigned inverse_mask = 0;
};

template<class Function>
void flagged(int y,int h,Function f) {
    // The leading letter of the distinguished cycle carries the new row.
    int index=0;
    for (Code suffix=1;suffix<(1u<<(y+h));++suffix) {
        int a=weight[suffix], b=length_of[suffix]-a;
        if (a>h-(h>0) || b>y-(h==0)) continue;
        Code first = suffix + ((1u+(h>0)) << length_of[suffix]);
        for (auto &rest:groups[y-b-(h==0)][h-a-(h>0)])
            f(index++,first,rest);
    }
}

std::vector<Star> graph(int y,int h,const Table &previous,const Table &out,const Table *raised) {
    int n=y+h;
    std::vector<Star> records;
    Index index;
    flagged(y,h,[&](int i, Code first,const Cycles &rest){
        auto result = index.emplace(rest.key(first),i);
        assert(result.second);
    });
    records.resize(index.size());
    flagged(y,h,[&](int i,Code first,const Cycles &rest) {
        Star &s=records[i];
        auto position = [&](Code word,const Table &t) {
            Cycles c=rest;
            c.insert(least[word]);
            return t.id.at(c.key());
        };
        int a=length_of[first];
        s.output=position(first,out);
        s.raised=raised ? position(first ^ (1u<<(a-1)),*raised) : -1;
        s.base = a==1 ? previous.id.at(rest.key()) : -1;
        int j=0;
        auto neighbour = [&](Code flag,const Cycles &other,int colour) {
            if (!colour) s.inverse_mask |= 1u<<j;
            s.neighbour[j++] = index.at(other.key(flag));
        };
        // Right multiplication by (flag,row) splits one cycle or joins two.
        for (int d=1;d<a;++d) {
            int tail=a-1-d;
            Code piece=(1u<<d)+((first>>tail)&((1u<<d)-1));
            Code remaining=((first>>(a-1))<<tail)+(first&((1u<<tail)-1));
            Cycles c=rest;
            c.insert(least[piece]);
            neighbour(remaining,c,piece&1);
        }
        for (int r=0;r<rest.count;++r) {
            Cycles c=rest; c.remove(r);
            Code other=rest.words[r];
            int b=length_of[other];
            Code mask=(1u<<b)-1,rot=other&mask;
            for (int d=0;d<b;++d) {
                int colour=rot>>(b-1);
                rot=((rot<<1)&mask)|colour;
                Code combined=(((first>>(a-1))<<b)+rot)<<(a-1);
                combined+=first&((1u<<(a-1))-1);
                neighbour(combined,c,colour);
            }
        }
        assert(j==n-1);
    });
    return records;
}

Table step(int y,int h,const Table &previous,const Table *raised=nullptr) {
    int n=y+h;
    Table out;
    out.init(y,h);
    auto stars=graph(y,h,previous,out,raised);
    size_t m=stars.size();
    std::vector<Integer> rhs(m),v(m),next(m);
    for (size_t i=0;i<m;++i) {
        auto &s=stars[i];
        if (s.base>=0) rhs[i]=previous.values[s.base]*(h ? 1 : 2);
        if (!h) for(int j=0;j<n-1;++j) {
            auto &t=stars[s.neighbour[j]];
            if (t.base>=0) rhs[i]+=previous.values[t.base];
        }
    }
    Integer divisor=1;
    for (int root=1-n;root<n;++root) {
        for (size_t i=0;i<m;++i) {
            const auto &s=stars[i];
            next[i]=(-root)*v[i];
            if (rhs[i]!=0) next[i]+=rhs[i]*divisor;
            for (int j=0;j<n-1;++j) next[i]+=v[s.neighbour[j]];
        }
        next.swap(v);
        divisor*=k-root;
    }
    out.denominator=previous.denominator*divisor;
    std::vector<bool> seen(out.values.size());
    for(size_t i=0;i<m;++i) {
        const auto &s=stars[i];
        Integer check=k*v[i],check_y=2*v[i];
        for (int j=0;j<n-1;++j) {
            const Integer &z=v[s.neighbour[j]];
            check-=z;
            if ((s.inverse_mask>>j)&1) check_y+=z;
        }
        assert(check==rhs[i]*divisor);
        if (raised) assert(check_y*raised->denominator==raised->values[s.raised]*out.denominator);
        if (seen[s.output]) assert(v[i]==out.values[s.output]);
        else { seen[s.output]=true; out.values[s.output]=v[i]; }
    }
    assert(std::count(seen.begin(),seen.end(),true)==int(out.values.size()));
    Integer gcd=out.denominator;
    for (const auto &z:out.values) mpz_gcd(gcd.get_mpz_t(),gcd.get_mpz_t(),z.get_mpz_t());
    out.denominator/=gcd;
    for (auto &z:out.values) z/=gcd;
    std::cout<<y<<' '<<h<<' '<<out.values.size()<<' '<<m<<' '<<(raised?m:0)
             <<' '<<out.denominator<<std::endl;
    return out;
}

int main(int argc,char**argv) {
    bool prefix = argc==3 && std::string(argv[1])=="--prefix";
    if (argc!=2 && !prefix) return 2;
    prepare();
    std::ofstream stream(argv[prefix?2:1]);
    if (!stream) return 3;
    std::cout<<"y h ordinary flagged raised denominator"<<std::endl;
    Table base;
    base.init(0,0);
    base.values[0]=1;
    if (prefix) {
        for (int y=0; y<9; ++y) {
            base.save(stream,y,0);
            Table next=step(y+1,0,base);
            step(y,1,base,&next).save(stream,y,1);
            base=std::move(next);
        }
        base.save(stream,9,0);
        return stream ? 0 : 4;
    }
    for(int y=1;y<=9;++y) base=step(y,0,base);
    base.save(stream,9,0);
    Table raised=step(10,0,base);
    for(int h=1;h<=9;++h) {
        if(h>1) raised=step(10,h-1,raised);
        base=step(9,h,base,&raised);
        base.save(stream,9,h);
    }
    return stream ? 0 : 4;
}
