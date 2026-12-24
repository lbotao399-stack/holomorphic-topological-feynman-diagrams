// Leading quadratic components tensored with one two-form symbol.
// The five symmetric exponents occupy five base-32 digits.
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <unordered_map>
#include <vector>

using Word = uint64_t;
using Polynomial = std::unordered_map<Word, int>;
using Weights = std::array<int, 5>;
static constexpr Word power(int j) { return Word(1) << (5 * j); }
static constexpr int degree(Word x, int j) { return (x >> (5 * j)) & 31; }
static constexpr int Q = 25;
static constexpr Word qs(int j) { return Word(1) << (Q + 3 * j); }
static constexpr int index(Word x, int j) { return (x >> (Q + 3 * j)) & 7; }
static constexpr Word quad(int i, int j, int k) {
    return i * qs(0) + std::min(j, k) * qs(1) + std::max(j, k) * qs(2);
}
static constexpr Word low = (Word(1) << Q) - 1;
static int mod;
static void add(Polynomial &out, Word x, int n){
    if (!n) return;
    int &v = out[x];
    v = (v + n) % mod;
}
static int inverse(int n) {
    assert(0 < n && n < mod);
    int p = 1;
    for (int k = mod - 2; k; k >>= 1) {
        if (k & 1) p = p * n % mod;
        n = n * n % mod;
    }
    return p;
}
static void action(Polynomial &out, const Polynomial &in, int j, int k, int c){
    for (auto [x, v] : in) if(v) {
        int a = c * v % mod;
        if (index(x, 0) == k) add(out, x - (k-j)*qs(0), -a);
        for (int it : {1, 2}) if (index(x,it) == j)
            add(out, x + (k-j)*qs(it), a);
        int count = degree(x,j);
        if (count) add(out, x - power(j) + power(k), count * a);
    }
}
static void reduce(Polynomial &out, Word x, int v) {
    int i = index(x,0), j = index(x,1), k = index(x,2);
    if (!i && (!j || !k)) {
        for (int r=1; r<5; r++) add(out, (x & low) + quad(r, r, j+k), -v);
    } else add(out, (x & low) + quad(i,j,k), v);
}
static Polynomial step(const Weights &w, int i, Polynomial in, bool last, int m){
    Polynomial part[5], out;
    part[i].swap(in);
    for(int j=i-1; j>=0; --j) {
        int c = -inverse(w[j] - w[i] + i - j - 1);
        for (int k=i; k>j; --k) action(part[j], part[k], j,k,c);
    }
    for(int j=0; j<=i; ++j) for(auto [x,v]:part[j]) if(v) {
        if (!last) {reduce(out,x+power(j),v); continue;}
        // (m+1) times the hook projector on the last, unsymmetrized letter.
        Polynomial z;
        reduce(z,x,v);
        for (auto [y,a] : z) if(a) {
            add(out,y+j*qs(3),m*a);
            for(int k=0; k<5; ++k) if(degree(y,k))
                add(out,y+power(j)-power(k)+k*qs(3),-degree(y,k)*a);
        }
    }
    return out;
}
extern "C" int append_hook(int prime, int *args, int *out){
    mod=prime;
    assert(prime==1009 || prime==1013);
    Weights w;
    for (int j=0; j<5; ++j) w[j]=args[j];
    const int i=args[10];
    const int n=args[11];
    Polynomial f;
    for(int j=0;j<n;++j) {
        int *a=args+12+4*j;
        f.emplace(quad(a[0],a[1],a[2]),a[3]);
    }
    int m=0;
    for (int k=4;k>=0;--k){
        int r=args[5+k]-(k==i)-w[k];
        assert(r>=0 && m+r<31);
        for(int j=0;j<r;++j){
            f=step(w,k,std::move(f),false,++m);
            ++w[k];
        }
    }
    f=step(w,i,std::move(f),true,m);
    int l=0;
    for (auto [x,c] : f) if(c) {
        assert(l<350);
        for(int j=0;j<4;++j) out[6*l+j]=index(x,j);
        out[6*l+4]=x&low;
        out[6*l+5]=(c+mod)%mod;
        ++l;
    }
    return l;
}
