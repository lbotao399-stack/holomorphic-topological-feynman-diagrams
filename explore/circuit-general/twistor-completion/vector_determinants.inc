// Every lane performs its own exact row pivoting, including zero determinants.
for (std::size_t entry=0;entry<square;++entry) {
    const lanes base=_mm512_set1_epi64(coefficients[entry]);
    for (int group=0;group<groups;++group) matrices[entry*groups+group]=base;
    for (int k=0;k<blocks;++k) {
        const word scalar=coefficients[std::size_t(k+1)*square+entry];
        if (!scalar) continue;
        const lanes value=_mm512_set1_epi64(scalar);
        for (int group=0;group<groups;++group)
            matrices[entry*groups+group]=vadd(matrices[entry*groups+group],
                vmul(vector_nodes[std::size_t(k)*groups+group],value,vp,vm,vc),vp);
    }
}
std::fill(determinants.begin(),determinants.end(),vone);
for (int column=0;column<dimension;++column) {
    pivot_prefix[0]=vone;
    for (int group=0;group<groups;++group) {
        const std::size_t diagonal=std::size_t(column*dimension+column)*groups+group;
        __mmask8 missing=_mm512_cmpeq_epi64_mask(matrices[diagonal],vzero);
        for (int row=column+1;row<dimension && missing;++row) {
            const std::size_t candidate=std::size_t(row*dimension+column)*groups+group;
            const __mmask8 chosen=missing & _mm512_cmpneq_epi64_mask(matrices[candidate],vzero);
            if (chosen) {
                for (int j=column;j<dimension;++j) {
                    const std::size_t first=std::size_t(column*dimension+j)*groups+group;
                    const std::size_t second=std::size_t(row*dimension+j)*groups+group;
                    const lanes saved=matrices[first];
                    matrices[first]=_mm512_mask_mov_epi64(matrices[first],chosen,matrices[second]);
                    matrices[second]=_mm512_mask_mov_epi64(matrices[second],chosen,saved);
                }
                determinants[group]=_mm512_mask_mov_epi64(determinants[group],chosen,
                    vsub(vzero,determinants[group],vp));
                missing &= ~chosen;
            }
        }
        determinants[group]=_mm512_mask_mov_epi64(determinants[group],missing,vzero);
        pivots[group]=_mm512_mask_mov_epi64(matrices[diagonal],missing,vone);
        pivot_prefix[group+1]=vmul(pivot_prefix[group],pivots[group],vp,vm,vc);
    }
    lanes inverse=vpower(pivot_prefix[groups],prime-2,vp,vm,vc);
    for (int group=groups-1;group>=0;--group) {
        inverse_pivots[group]=vmul(inverse,pivot_prefix[group],vp,vm,vc);
        inverse=vmul(inverse,pivots[group],vp,vm,vc);
    }
    for (int group=0;group<groups;++group)
        determinants[group]=vmul(determinants[group],pivots[group],vp,vm,vc);
    for (int row=column+1;row<dimension;++row) {
        for (int group=0;group<groups;++group) {
            const std::size_t first=std::size_t(row*dimension+column)*groups+group;
            const lanes factor=vmul(matrices[first],inverse_pivots[group],vp,vm,vc);
            for (int j=column+1;j<dimension;++j) {
                const std::size_t target=std::size_t(row*dimension+j)*groups+group;
                const std::size_t source=std::size_t(column*dimension+j)*groups+group;
                matrices[target]=vsub(matrices[target],vmul(factor,matrices[source],vp,vm,vc),vp);
            }
            matrices[first]=vzero;
        }
    }
}
