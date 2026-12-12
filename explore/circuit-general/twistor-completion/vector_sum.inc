for (int j=0;j<columns;++j) {
    lanes total=vzero;
    for (int group=0;group<groups;++group) {
        lanes term=vmul(vector_weights[group],determinants[group],vp,vm,vc);
        if (j) term=vmul(term,vector_nodes[std::size_t(j-1)*groups+group],vp,vm,vc);
        total=vadd(total,term,vp);
    }
    alignas(64) word sums[8];
    _mm512_store_si512(sums,total);
    word scalar=0;
    for (int lane=0;lane<8;++lane) scalar=add(scalar,sums[lane],prime);
    result[j]=scalar;
}
