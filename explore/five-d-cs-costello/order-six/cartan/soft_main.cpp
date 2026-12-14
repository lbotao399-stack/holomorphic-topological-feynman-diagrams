// Driver for the signed six-loop exterior product in ../color-spans/values.cpp.
// At a trivalent graph, index 0 represents the variation, with dM=0 there.
int main() {
    prepare();
    int count;
    std::cin>>count;
    constexpr int identity[4]={0,1,2,3};
    int tag;
    while(std::cin>>tag) {
        for(auto &r:cycle)for(int e=1;e<19;++e){int x;std::cin>>x;r[e]=x;}
        for(int j=0;j<2;++j)for(int e=1;e<19;++e){int x;std::cin>>x;flow[j][e]=x;}
        int dirs[7][18][2];
        for(auto &r:dirs)for(auto &s:r)for(auto &x:s)std::cin>>x;
        assert(std::cin);
        for(int pt=0;pt<count;++pt) {
            for(int e=1;e<19;++e)
                t[e]=1+((17*tag+15485863*pt+491*e+83*e*e)
                       *(int64_t)(129+193*e+13*e*tag+pt*77))%50003;
            solve();
            std::cout<<tag<<" "<<pt;
            for(auto &row:dirs) {
                for(int a=0;a<2;++a)for(int i=0;i<6;++i) {
                    F v=0;
                    for(int e=1;e<19;++e) v-=t[e]*cycle[i][e]*row[e-1][a];
                    velocity[6*a+i]=v;
                }
                // The gauge edge has zero-based index 17 on the actual 18 edges.
                std::cout<<" "<<(F(-1)*density(identity)).v;
            }
            std::cout<<"\n";
        }
    }
}
