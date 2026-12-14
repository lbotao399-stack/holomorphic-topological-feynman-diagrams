// Reuse Wick tensors and path antisymmetrization. Recompute signs, all raw
// momentum determinants and the full expectation with independent formulas.
#define main nine_source_main
#include "../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/theta.cpp"
#undef main

namespace replay {
using Key = array<int,9>;
using Powers = array<int,6>;
using Moments = array<array<LL,9>,9>;
LL bin[9][9], denominator, scale;
array<vector<pair<Powers,I>>,N> weights;

LL rise(int a, int n) {
    LL t=1;
    for (int k=0; k<n; ++k) t*=a+k;
    return t;
}

void setup() {
    denominator=1;
    for(int i=0; i<=8; i++) {
        for(int j=0; j<=i; j++)
            bin[i][j]=(j && j<i) ? bin[i-1][j-1]+bin[i-1][j] : 1;
        for(int j=0; j<=8-i; j++)
            denominator=lcm(denominator,rise(shape[0],i)*rise(shape[1],j)*rise(shape[2],8-i-j));
    }
    scale=1;
    for (int i=0; i<8; ++i) scale*=13+2*i;
    // Expand ell_P = sum_{R != P}(w_P m_R - w_R m_P) as a
    // homogeneous expression in all three conductances.
    vector<map<Key,int>> poly(N);
    poly[0][Key{}]=1;
    for(int k=0; k<N; ++k) {
        int x=k, deg=0, f=-1;
        for (int j=0; j<4; ++j) {
            if(x%9) f=j;
            deg+=x%9; x/=9;
        }
        if (deg>8) continue;
        if (f>=0) {
            int P=f/2, c=f%2;
            for(auto const &[old,v]:poly[k-unit[f]]) {
                for (int R=0; R<3; ++R) if(R!=P) {
                    Key a=old,b=old;
                    a[P]++; a[3+2*R+c]++;
                    b[R]++; b[3+2*P+c]++;
                    poly[k][a]+=v; poly[k][b]-=v;
                }
            }
        }
        map<Powers,I> collected;
        for(auto const &[entry,v]:poly[k]) {
            I w=v;
            for(int j=deg; j<8; ++j) w*=13+2*j;
            LL div=1;
            for(int P=0; P<3; P++) {
                for(int j=0; j<entry[P]; ++j) w*=13-2*shape[P]+2*j;
                div*=rise(shape[P],entry[3+2*P]+entry[4+2*P]);
            }
            assert(denominator%div==0);
            Powers m;
            copy(entry.begin()+3,entry.end(),m.begin());
            collected[m]+=w*(denominator/div);
        }
        for(auto const &[m,w]:collected)
            if(w) weights[k].emplace_back(m,w);
    }
}

Moments ordered(int P) {
    // T_1 = largest of d independent uniform times. Condition on T_1,
    // divide all later times by it and strip the first interior label.
    Moments F{};
    F[0][0]=1;
    int d=0;
    for(auto it=vertices[P].rbegin(); it!=vertices[P].rend(); ++it) {
        d++;
        int h=labels[*it-1];
        if (h>=4) continue;
        LL u[9]={1},v[9]={1};
        for(int k=1;k<=8;k++) {
            u[k]=u[k-1]*hard[h][0]; v[k]=v[k-1]*hard[h][1];
        }
        Moments G{};
        for(int x=0;x<=8;x++) for(int y=0;y<=8-x;y++)
            for(int i=0;i<=x;i++) for(int j=0;j<=y;j++)
                G[x][y]+=F[i][j]*bin[x][i]*bin[y][j]*u[x-i]*v[y-j]
                           *rise(d+i+j,x+y-i-j);
        F=G;
    }
    assert(d==shape[P]-1);
    return F;
}

mpz_class evaluate(const Poly &z) {
    auto A=ordered(0),B=ordered(1),C=ordered(2);
    mpz_class val=0;
    for(auto [k,v]:z.v) {
        I sum=0;
        assert(!weights[k].empty());
        for(auto const &[m,w]:weights[k])
            sum+=w*A[m[0]][m[1]]*B[m[2]][m[3]]*C[m[4]][m[5]];
        val+=convert(sum)*long(v);
    }
    return val;
}

int full_determinants(int &survivors) {
    int d=0;
    array<int,6> a={4,4,5,5,6,6};
    do {
        array<array<int,10>,10> M{};
        int j=0, sign=1;
        auto w=labels;
        for(int i=0; i<10; ++i) {
            int h=w[i]=(labels[i]==4?a[j++]:labels[i]);
            for(int z=0; z<i; z++) if(w[z]>h) sign=-sign;
            array<int,5> q{};
            if (h>=4) q[h-2]=1;
            else {
                q[0]=hard[h][0]; q[1]=hard[h][1];
                if(h==3) q[2]=q[3]=q[4]=-2;
            }
            for (int b=0;b<2;b++) if(path[i]==1 || path[i]==2*b)
                for(int c=0;c<5;c++) M[5*b+c][i]=q[c];
        }
        int x=det10(M)*sign;
        bool split=true;
        for(int i=0;i<10;i++) for(int k=0;k<i;k++)
            if(w[i]==w[k] && path[i]==path[k]) split=false;
        assert(x==(split?determinant():0));
        if(x) {
            assert(d==0 || d==x);
            d=x; survivors++;
        }
    }while(next_permutation(a.begin(),a.end()));
    return d;
}
}

int main(int argc,char**argv) {
    assert(argc==3);
    for(int i=0;i<3;i++) shape[i]=argv[1][i]-'0';
    hard[2][1]=atoi(argv[2]); hard[3][1]=-hard[2][1]-1;
    topology(shape);
    for(int P=0;P<3;P++) for(int j:vertices[P]) path[j-1]=P;
    FlowPlans flows(9);
    replay::setup();
    labels={0,1,2,3,4,4,4,4,4,4};
    mpz_class sum=0;
    int survivors=0, groups=0, live=0;
    do {
        int d=replay::full_determinants(survivors);
        if(!d) continue;
        groups++;
        delta={};
        int odd=-1;
        for(int j=0;j<10;j++) {
            int h=labels[j],P=path[j];
            before[j]=delta[P];
            if(h==0) odd=j;
            if(h<4) for(int c=0;c<2;c++) delta[P][c]+=hard[h][c];
        }
        auto &list=flows.by_sites[1023^(1<<odd)];
        assert(list.size()==4);
        vector<pair<Poly,int>> words;
        for(auto &f:list) words.emplace_back(Block(f).run(),f.wick);
        for(auto &[z,s]:words) add(z,s);
        auto z=finish();
        if(z.v.empty()) continue;
        live++;
        sum+=replay::evaluate(z)*(8*d);
    }while(next_permutation(labels.begin(),labels.end()));
    mpq_class value(sum,convert(I(replay::denominator)*replay::scale));
    value.canonicalize();
    cout<<survivors<<" "<<groups<<" "<<live<<" "<<value<<endl;
}
