// Exact fourth- and fifth-order insertions on the existing five two-loop integrands.
#define main unmarked_theta_main
#include "../../third-order/constant-forms/planar-nine/theta.cpp"
#undef main

namespace marked {
constexpr int max_degree=16;
int d;
using Powers=array<int,4>;
using Means=array<int,6>;
using Terms=map<Powers,LL>;

// Every vertex area is squared. A soft bivalent input has zero planar area.
Terms insertion(){
    Terms ans;
    vector<Poly> squares;
    auto square=[&](const Poly& x,const Poly& y,const Poly& z,const Poly& w){
        mul(x,w); mul(y,z,-1);
        auto a=finish();
        mul(a,a);
        squares.emplace_back(finish());
    };
    for(int side:{0,1})
        square(linear(0,0,side*delta[0][0]),linear(0,1,side*delta[0][1]),
               linear(1,0,side*delta[1][0]),linear(1,1,side*delta[1][1]));
    for(int i=0;i<10;++i)if(labels[i]<4){
        auto p=hard[labels[i]];
        square(linear(path[i],0,before[i][0]),linear(path[i],1,before[i][1]),
               one(p[0]),one(p[1]));
    }
    assert(squares.size()==6);
    // At fifth order store ten times the insertion, dividing at the end.
    for(int i=0;i<6;++i){
        if(d==12)add(squares[i]);
        else {
            mul(squares[i],squares[i],3);
            for(int j=0;j<i;++j)mul(squares[i],squares[j],10);
        }
    }
    auto p=finish();
    for(auto [k,h]:p.v)ans[exponents(k)]+=h;
    return ans;
}

// The original integrand has degree at most eight. Expand the extra
// powers in ordinary exponent tuples to avoid carrying in its radix-nine keys.
Terms product(const Poly& p){
    auto factor=insertion();
    Terms ans;
    for(auto [k,v]:p.v)for(auto [e,h]:factor){
        auto q=exponents(k);
        for(int j=0;j<4;++j)q[j]+=e[j];
        assert(accumulate(q.begin(),q.end(),0)<=d);
        ans[q]+=v*h;
    }
    return ans;
}

constexpr int n=max_degree+1;
LL C[n][n],fact[n],pathden[3][n];
I angular[n],weight[3][n],den;
// The same monomial in path means occurs in many conditional moments.
// Evaluate it once per assignment. Split at 55 bits before multiplication.
constexpr I base=I(1)<<55;
struct Limbs {
    LL lo,hi;
    void assign(I x){
        assert(-I(LLONG_MAX)<=x/base && x/base<=I(LLONG_MAX));
        lo=LL(x%base); hi=LL(x/base);
    }
};
struct Moment {Means m; I scale; Limbs parts{}; int last=0;};
struct Coefficient {int id; Limbs parts;};
map<Means,int> lookup;
vector<Moment> moments;
map<Powers,vector<Coefficient>> cache;
int stamp=0;
int index_of(Means m){
    auto [it,fresh]=lookup.try_emplace(m,int(moments.size()));
    if(fresh){
        LL q=1;
        for(int r=0;r<3;++r)q*=pathden[r][m[2*r]+m[2*r+1]];
        assert(den%q==0);
        moments.push_back({m,den/q});
    }
    return it->second;
}

void init(){
    fact[0]=angular[0]=1;
    for(int i=0;i<=d;++i){
        C[i][0]=C[i][i]=1;
        for(int j=1;j<i;++j) C[i][j]=C[i-1][j-1]+C[i-1][j];
        if(i){fact[i]=i*fact[i-1]; angular[i]=(11+2*i)*angular[i-1];}
    }
    for(int p=0;p<3;++p){
        pathden[p][0]=weight[p][0]=1;
        for(int i=1;i<=d;++i){
            pathden[p][i]=(shape[p]+i-1)*pathden[p][i-1];
            weight[p][i]=(11-2*shape[p]+2*i)*weight[p][i-1];
        }
    }
    den=1;
    for(int i=0;i<=d;++i)for(int j=0;j<=d-i;++j){
        LL q=pathden[0][i]*pathden[1][j]*pathden[2][d-i-j];
        den*=q/gcd(q,LL(den%q));
    }
}

// Condition on the path means. Expand ell_P=w_P(m_A+m_B+m_C)-m_P.
const auto& conditional(Powers e){
    auto [it,fresh]=cache.try_emplace(e);
    if(!fresh)return it->second;
    map<Means,I> terms;
    int degree=accumulate(e.begin(),e.end(),0);
    for(int i=0;i<=e[0];++i)for(int j=0;j<=e[1];++j)
    for(int k=0;k<=e[2];++k)for(int l=0;l<=e[3];++l){
        int u=i+k,v=j+l;
        I a=C[e[0]][i]*C[e[1]][j]*C[e[2]][k]*C[e[3]][l];
        if((degree-u-v)%2)a=-a;
        a*=I(weight[0][i+j])*weight[1][k+l]*(angular[d]/angular[u+v]);
        for(int r=0;r<=u;++r)for(int s=0;s<=u-r;++s)
        for(int t=0;t<=v;++t)for(int h=0;h<=v-t;++h){
            Means m{e[0]-i+r,e[1]-j+t,e[2]-k+s,e[3]-l+h,u-r-s,v-t-h};
            terms[m]+=a*C[u][r]*C[u-r][s]*C[v][t]*C[v-t][h];
        }
    }
    it->second.reserve(terms.size());
    for(auto [m,a]:terms)if(a){
        Limbs value; value.assign(a);
        it->second.push_back({index_of(m),value});
    }

    return it->second;
}

mpz_class expectation(const Terms& p){
    ++stamp;
    I H[3][n][n]={};
    for(int r=0;r<3;++r){
        H[r][0][0]=1;
        for(int v:vertices[r]){
            auto q=before[v-1];
            int j=labels[v-1];
            if(j<4)for(int i=0;i<2;++i)q[i]+=hard[j][i];
            for(int x=0;x<=d;++x)for(int y=0;y<=d-x;++y){
                if(x)H[r][x][y]+=q[0]*H[r][x-1][y];
                if(y)H[r][x][y]+=q[1]*H[r][x][y-1];
            }
        }
        for(int x=0;x<=d;++x)for(int y=0;y<=d-x;++y)H[r][x][y]*=fact[x]*fact[y];
    }
    mpz_class result=0;
    for(auto [e,b]:p)if(b){
        // Accumulate a*n in three signed limbs. All fixed-width operations
        // are overflow-trapped. GMP recombines them before multiplying by b.
        I lo=0,mi=0,hi=0;
        for(auto [id,a]:conditional(e)){
            auto& z=moments[id];
            if(z.last!=stamp){
                auto& m=z.m;
                z.parts.assign(z.scale*H[0][m[0]][m[1]]*H[1][m[2]][m[3]]*H[2][m[4]][m[5]]);
                z.last=stamp;
            }
            auto x=z.parts;
            lo+=I(x.lo)*a.lo;
            mi+=I(x.lo)*a.hi+I(x.hi)*a.lo;
            hi+=I(x.hi)*a.hi;
        }
        result+=(convert(lo)+(convert(mi)<<55)+(convert(hi)<<110))*long(b);
    }
    return result;
}
} // namespace marked

int main(int argc,char** argv){
    assert((argc==2 || (argc==3 && string(argv[2])=="5")) && string(argv[1]).size()==3);
    bool fifth=argc==3;
    marked::d=fifth?16:12;
    for(int i=0;i<3;++i)shape[i]=argv[1][i]-'0';
    assert(accumulate(shape.begin(),shape.end(),0)==13);
    for(int n:shape)assert(n>=1 && n<=6);
    topology(shape);
    for(int p=0;p<3;++p)for(int v:vertices[p])path[v-1]=p;
    FlowPlans flows(9);
    marked::init();
    vector<Pt> frames=fifth?vector<Pt>{{1,2},{2,3},{1,3}}:vector<Pt>{{2,3},{2,4}};
    for(auto [x,y]:frames){
        hard[2]={x,y}; hard[3]={-x-1,-y-1};
        labels={0,1,2,3,4,4,4,4,4,4};
        int count=0,live=0,controls=0,verified=0;
        mpz_class sum=0;
        do{
            int det=determinant();
            if(!det)continue;
            delta={}; int slot=-1;
            for(int i=0;i<10;++i){
                int j=labels[i]; before[i]=delta[path[i]];
                if(j<4)for(int h=0;h<2;++h)delta[path[i]][h]+=hard[j][h];
                if(!j)slot=i;
            }
            const auto& list=flows.by_sites[1023^(1<<slot)];
            vector<Poly> terms;
            for(auto& f:list)terms.push_back(Block(f).run());
            for(size_t j=0;j<list.size();++j)add(terms[j],list[j].wick);
            auto z=finish();
            if(count++%487==1){
                verified+=control(z,det,list,controls%3);
                ++controls;
            }
            if(!z.v.empty()){
                ++live;
                sum+=marked::expectation(marked::product(z))*(8*det);
            }
        }while(next_permutation(labels.begin(),labels.end()));
        mpq_class mean(sum,convert(marked::den)*convert(marked::angular[marked::d])*(fifth?10:1));
        mean.canonicalize();
        cout<<argv[1]<<" ";
        if(fifth)cout<<x<<" ";
        cout<<y<<" "<<count<<" "<<live<<" "<<controls<<" "<<verified<<" "<<mean<<endl;
    }
}
