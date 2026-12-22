/* input: ncase; per case: n m alpha nlev; tips n*(m+1) state masks (bit0 = '-', bit1 = '0' absent, ...); ntrees; per tree: n-1 lines: node left right in postorder */
int main(){int C;if(scanf("%d",&C)!=1)return 1;
  while(C--){int n,m,nl;double al;if(scanf("%d %d %lf %d",&n,&m,&al,&nl)!=4)return 1;
    std::vector<int> tl(n*(m+1));std::vector<uint32_t> ts;for(auto&x:tl){unsigned v;if(scanf("%u",&v)!=1)return 1;size_t k=0;for(;k<ts.size();k++)if(ts[k]==v)break;if(k==ts.size())ts.push_back(v);x=(int)k;}
    HierarchyBlock b;b.primary_char=0;for(int j=1;j<=m;j++)b.secondary_chars.push_back(j);b.n_secondaries=m;b.absent_state=1;int T;if(scanf("%d",&T)!=1)return 1;
    while(T--){TreeState t;t.n_tip=n;t.n_internal=n-1;t.n_node=2*n-1;t.parent.assign(2*n-1,-1);t.left.assign(n-1,0);t.right.assign(n-1,0);for(int i=0;i<n-1;i++){int v,l,r;if(scanf("%d %d %d",&v,&l,&r)!=3)return 1;t.left[v-n]=l;t.right[v-n]=r;t.parent[l]=t.parent[r]=v;t.postorder.push_back(v);}
      printf("%.9f\n",score_hierarchy_block(t,b,al,tl,m+1,0,ts,nl));}}}
