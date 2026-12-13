// Independent read-only check on explicit permutations of the 9+j slots.
// Run with the decompressed all-column coefficient archive on standard input.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>

using Word = std::uint64_t;
using Table = std::unordered_map<Word,mpz_class>;
using Perm = std::array<unsigned,18>;

void require(bool x) {
    if (!x) throw std::runtime_error("coefficient or coverage mismatch");
}

struct Diagram {
    unsigned n = 0;
    Perm p{}, colour{};
    Diagram() = default;
    Diagram(Word id, unsigned size) {
        n = size;
        unsigned start = 0;
        for (unsigned i=0; i<n; ++i) {
            unsigned d = (id>>(2*(n-1-i)))&3;
            colour[i] = d>>1;
            p[i] = (d&1) ? start : i+1;
            if (d&1) start = i+1;
        }
        require(start==n && id>>(2*n)==0);
    }

    // Names of slots can be arbitrary. Trace their actual permutation,
    // without any cut-and-join recurrence. A removed slot must be fixed.
    Word canonical(unsigned omit=18, Word *orbit=nullptr) const {
        unsigned seen = 1u<<omit;
        std::array<unsigned,18> types{};
        unsigned count=0;
        Word stabilizer=1;
        for (unsigned i=0; i<n; ++i) {
            if (seen & (1u<<i)) continue;
            unsigned len=0, raw=0, a=i;
            do {
                seen |= 1u<<a;
                raw = raw*2+colour[a];
                ++len;
                a=p[a];
            } while (a!=i);
            unsigned minimum=raw, sym=0, shift=raw;
            for (unsigned r=0; r<len; ++r) {
                shift=(shift>>1)|((shift&1)<<(len-1));
                minimum=std::min(minimum,shift);
                sym+=shift==raw;
            }
            stabilizer*=sym;
            unsigned type = minimum+(1u<<len);
            unsigned j=count++;
            while(j && types[j-1]>type) {types[j]=types[j-1]; --j;}
            types[j]=type;
        }
        Word result=0;
        unsigned same=1;
        for (unsigned i=0; i<count; ++i) {
            unsigned t=types[i];
            same = (i && types[i-1]==t) ? same+1 : 1;
            stabilizer*=same;
            for (int b=30-__builtin_clz(t); b>=0; --b)
                result=(result<<2)+2*((t>>b)&1)+(b==0);
        }
        if (orbit) {
            unsigned h=std::accumulate(colour.begin(),colour.begin()+n,0u);
            Word total=1;
            for (unsigned i=1;i<=h;++i) total*=i;
            for (unsigned i=1;i<=n-h;++i) total*=i;
            require(total%stabilizer==0);
            *orbit=total/stabilizer;
        }
        return result;
    }
};

unsigned cycles(const Perm &p,unsigned n) {
    unsigned seen=0,z=0;
    for (unsigned i=0;i<n;++i) if (!(seen&(1u<<i))) {
        ++z;
        for (unsigned a=i; !(seen&(1u<<a)); a=p[a]) seen|=1u<<a;
    }
    return z;
}

// Test F(9,0) G^-(18) = G^+(2) on every conjugacy class by
// explicitly multiplying all 9! permutations against each target.
void vacuum(const Table &f,const mpz_class &d) {
    std::vector<Perm> targets;
    for (const auto &q:f) targets.push_back(Diagram(q.first,9).p);
    require(targets.size()==30);
    std::vector<mpz_class> sums(targets.size());
    mpz_class kernel[10];
    kernel[0]=-1;
    for (int a=1;a<=9;++a) kernel[a]=-18*kernel[a-1];
    Diagram sigma;
    sigma.n=9;
    std::iota(sigma.p.begin(),sigma.p.end(),0);
    unsigned terms=0;
    do {
        ++terms;
        const auto &weight=f.at(sigma.canonical());
        Perm inverse{},composed{};
        for (unsigned j=0;j<9;++j) inverse[sigma.p[j]]=j;
        for (unsigned i=0;i<targets.size();++i) {
            for (unsigned j=0;j<9;++j) composed[j]=inverse[targets[i][j]];
            sums[i]+=weight*kernel[cycles(composed,9)];
        }
    } while(std::next_permutation(sigma.p.begin(),sigma.p.begin()+9));
    require(terms==362880);
    for (unsigned i=0;i<targets.size();++i)
        require(sums[i]==d*(1u<<cycles(targets[i],9)));
    std::cout<<"vacuum_convolution "<<targets.size()<<" "<<terms*targets.size()<<"\n";
}

int main() {
    Table previous;
    mpz_class prev_den;
    Word fact=1;
    for (unsigned i=1;i<=8;++i) fact*=i;
    for (unsigned h=0;h<=9;++h) {
        unsigned n=9+h,y,t,count;
        mpz_class denominator;
        std::cin>>y>>t>>denominator>>count;
        require(std::cin && y==9 && t==h && denominator>0);
        Table f;
        f.reserve(count);
        Word covered=0, flagged=0;
        fact*=n;
        for (unsigned j=0;j<count;++j) {
            Word key;
            mpz_class value;
            std::cin>>key>>value;
            require(std::cin && f.emplace(key,value).second);
            Diagram g(key,n);
            Word orbit;
            require(std::accumulate(g.colour.begin(),g.colour.end(),0u)==h);
            require(g.canonical(18,&orbit)==key);
            covered+=orbit;
        }
        require(covered==fact);
        if (!h) vacuum(f,denominator);
        Table raised;
        for (const auto &entry:f) {
            Diagram g(entry.first,n);
            for (unsigned i=0;i<n;++i) if (g.colour[i]) {
                ++flagged;
                mpz_class ordinary=18*entry.second, inverse=2*entry.second;
                for (unsigned j=0;j<n;++j) if(i!=j) {
                    std::swap(g.p[i],g.p[j]);
                    const auto &v=f.at(g.canonical());
                    ordinary-=v;
                    if (!g.colour[j]) inverse+=v;
                    std::swap(g.p[i],g.p[j]);
                }
                if(g.p[i]!=i) require(ordinary==0);
                else require(ordinary*prev_den==previous.at(g.canonical(i))*denominator);
                g.colour[i]=0;
                auto res=raised.emplace(g.canonical(),inverse);
                require(res.second || res.first->second==inverse);
                g.colour[i]=1;
            }
        }
        if (h) {
            Word total=0;
            for (const auto &entry:raised) {
                Diagram g(entry.first,n);
                Word orbit;
                require(g.canonical(18,&orbit)==entry.first);
                total+=orbit;
            }
            require(total==fact);
        }
        std::cout<<"column "<<h<<" "<<count<<" "<<covered<<" "<<flagged<<" "<<raised.size()<<std::endl;
        previous.swap(f);
        prev_den=denominator;
    }
    std::string extra;
    require(!(std::cin>>extra));
}
