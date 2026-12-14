// Exact box interpolation for the two degree-thirteen faces.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <gmpxx.h>
using namespace std;
struct Op { char kind; long x,y; };
struct Row {int out,low[15];};
int main(){
    ios::sync_with_stdio(false);
    int n,u,m,limit;
    if(!(cin>>n>>u>>m>>limit))return 1;
    array<int,15> degree,skip;
    int volume=1;
    for (int j=0;j<15;j++){
        cin>>degree[j];
        skip[j]=volume;
        volume*=degree[j]+1;
    }
    vector<Op> ops(n);
    for(auto &o:ops)cin>>o.kind>>o.x>>o.y;
    vector<Row> rows(m);
    for(auto &r:rows){
        cin>>r.out;
        for (int &a:r.low)cin>>a;
    }
    assert(cin);
    vector<mpz_class> vals(n);
    vector<mpz_class> out(volume*m);
    for (int i=0;i<n;i++) if (ops[i].kind=='k') vals[i]=ops[i].x;
    vector<int> ord(volume);
    int used=0;
    for(int i=0;i<volume;i++){
        long x[15],total=0;
        for(int j=0;j<15;j++){
            total+=i/skip[j]%(degree[j]+1);
            x[j]=1+i/skip[j]%(degree[j]+1);
        }
        ord[i]=total;
        if (total>limit)continue;
        used++;
        for(int j=0;j<n;j++){
            const auto &o=ops[j];
            if(o.kind=='v')vals[j]=x[o.x];
            if(o.kind=='+')mpz_add(vals[j].get_mpz_t(),vals[o.x].get_mpz_t(),vals[o.y].get_mpz_t());
            if(o.kind=='*')mpz_mul(vals[j].get_mpz_t(),vals[o.x].get_mpz_t(),vals[o.y].get_mpz_t());
        }
        mpz_class common;
        mpz_pow_ui(common.get_mpz_t(),vals[u].get_mpz_t(),6);
        common*=x[14];
        assert(common>0);
        for(int j=0;j<m;j++){
            mpz_class div=common;
            for(int k=0;k<15;k++)for(int z=0;z<rows[j].low[k];z++)div*=x[k];
            auto &num=vals[rows[j].out];
            assert(mpz_divisible_p(num.get_mpz_t(),div.get_mpz_t()));
            mpz_divexact(out[m*i+j].get_mpz_t(),num.get_mpz_t(),div.get_mpz_t());
        }
    }
    cout<<used<<'\n';
    // Newton coefficients on the downward closed grid.
    for(int k=0;k<15;k++)for(int s=1;s<=degree[k];s++)
        for(int i=volume-1;i>=0;i--){
            if(ord[i]>limit || i/skip[k]%(degree[k]+1)<s)continue;
            for(int j=0;j<m;j++){
                auto &v=out[m*i+j];
                v-=out[m*(i-skip[k])+j];
                assert(mpz_divisible_ui_p(v.get_mpz_t(),s));
                mpz_divexact_ui(v.get_mpz_t(),v.get_mpz_t(),s);
            }
        }
    // Horner conversion from Newton products to ordinary monomials.
    for(int k=0;k<15;k++)for(int s=degree[k];s>=1;s--)
        for(int i=0;i<volume;i++){
            if(ord[i]>limit || i/skip[k]%(degree[k]+1)<s)continue;
            for(int j=0;j<m;j++)out[m*(i-skip[k])+j]-=out[m*i+j]*s;
        }
    for(int i=0;i<volume;i++)for(int j=0;j<m;j++){
        const auto &v=out[m*i+j];
        if(v!=0)cout<<j<<' '<<i<<' '<<v<<'\n';
    }
}
