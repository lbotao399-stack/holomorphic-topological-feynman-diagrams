import pickle,sys
# Load only the trusted local cache produced by the existing source builder.
rows=pickle.load(open(sys.argv[1],'rb'))
bad=0
for (i,j,k,l,m,n,p,q,r,s),c in rows.items():
 assert rows[(l,m,n,i,j,k,q,p,r,s)]==c
 bad+=rows.get((l,m,n,i,j,k,q,p,s,r))!=c
assert len(rows)==15842 and bad==11578
print('PASS: all 15842 signed rows replay the exact reflected symmetry')
