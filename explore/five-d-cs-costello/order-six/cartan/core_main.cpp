// Integrate the three mark fractions with a rational cubature.
// Reuse the signed density in ../color-spans/values.cpp and soft_main.cpp.
#include <vector>
int main() {
    prepare();
    int count;
    std::cin >> count;
    // The three fractions and the cubature weight in F_p.
    std::vector<std::array<F,4>> cubature(count);
    for (auto &s : cubature)
        for (auto &x : s) std::cin >> x.v;
    constexpr int identity[4]={0,1,2,3};
    int core, tag, reciprocal;
    while (std::cin >> core >> tag >> reciprocal) {
        int mark[15];
        for (int &x : mark) std::cin >> x;
        for (auto &r : cycle) for (int e=1;e<19;++e) {
            int x; std::cin >> x; r[e]=x;
        }
        for (int j=0;j<2;++j) for (int e=1;e<19;++e) {
            int x; std::cin >> x; flow[j][e]=x;
        }
        F w[3][18][2];
        bool active[3]{};
        for (int d=0;d<3;++d) for (auto &v : w[d]) for (auto &s : v) {
            int x; std::cin >> x; s=x;
            active[d] = active[d] || x!=0;
        }
        assert(std::cin);
        std::cout << core << ' ' << tag;
        for (int pt=1;pt<=3;++pt) {
            F totals[15], jacobian=F(reciprocal).inverse();
            for (int k=0;k<15;++k) {
                totals[k]=1+((17*core+15485863*pt+491*k+83*k*k)
                    *(int64_t)(129+193*k+13*k*core+pt*77))%50003;
                if(mark[k]) jacobian=jacobian*totals[k];
            }
            F integrated[3]{};
            for (auto &sample : cubature) {
                int endpoint=1, column=0;
                for (int k=0;k<15;++k) {
                    if(mark[k]) {
                        F x=totals[k]*sample[column++];
                        t[endpoint++]=totals[k]-x;
                        t[endpoint++]=x;
                    } else t[endpoint++]=totals[k];
                }
                assert(endpoint==19 && column==3);
                solve();
                for (int d=0;d<3;++d) if(active[d]) {
                    for(int a=0;a<2;++a) for(int i=0;i<6;++i) {
                        F v=0;
                        for(int e=1;e<19;++e) v-=t[e]*cycle[i][e]*w[d][e-1][a];
                        velocity[6*a+i]=v;
                    }
                    integrated[d]-=sample[3]*density(identity);
                }
            }
            for(auto &x : integrated) std::cout << ' ' << (jacobian*x).v;
        }
        std::cout << '\n';
    }
}
