// For large databases, keep locations of reduced-alphabet spaced
// words instead of a substitution screen for every residue.
struct SeedIndex {
    int groups=0, targets;
    static constexpr int width=5;
    const Set& db;
    struct Loc {int i,j;};
    vector<Loc> loc;
    vector<size_t> beg;
    int group[S];

    int key(const Byte *x)const{
        int k=0;
        for(int r:{0,1,3,4}) k=k*groups+group[x[r]];
        return k;
    }
    SeedIndex(const Set& db,const Plan &plan):targets(plan.targets),db(db) {
        if(!plan.sparse)return;
        auto add=[&](const char *set){
            for(;*set;set++)group[alphabet.find(*set)]=groups;
            groups++;
        };
        for(auto s:{"ILV","M","FYW","A","ST","G","P","C","DN","EQ","KR","H"})add(s);
        group[A]=groups++;
        int range=groups*groups*groups*groups;
        beg.resize(range+1);
        for(int i=0;i<targets;i++){
            auto &p=db[i];
            for(int j=0;j<=p.len()-width;j++)++beg[key(&p.x[j])+1];
        }
        for(int k=0;k<range;k++)beg[k+1]+=beg[k];
        loc.resize(beg.back());
        vector<size_t> next=beg;
        for(int i=0;i<targets;i++){
            auto &p=db[i];
            for(int j=0;j<=p.len()-width;j++) loc[next[key(&p.x[j])]++]={i,j};
        }
    }
    vector<int> shortlist(int id,int limit,const Matrix& m,const vector<double> &length)const{
        int mat[S][S];
        for(int a=0;a<S;a++)for(int b=0;b<S;b++)mat[a][b]=m[a][b];
        const auto &x=db[id].x;
        int n=x.size();
        vector<int> scores(targets);
        int maxlist=max(160.,loc.size()*.001);
        for(int k=0;k<=n-width;++k){
            int code=key(&x[k]);
            auto from=beg[code],to=beg[code+1];
            if(to-from>(size_t)maxlist) continue;
            for(auto l=from;l<to;l++){
                auto [i,j]=loc[l];
                if(i==id)continue;
                const auto &y=db[i].x;
                int a=0;
                for(int r=0;r<width;r++)a+=mat[x[k+r]][y[j+r]];
                if(a<5)continue;
                int best=a,s=a;
                int end=min({n-k,(int)y.size()-j,64});
                for(int r=width;r<end && best-s<10;r++){
                    s+=mat[x[k+r]][y[j+r]];
                    best=max(best,s);
                }
                s=best;
                int len=min({k,j,60});
                for(int r=1;r<=len&&best-s<10;r++){
                    s+=mat[x[k-r]][y[j-r]];
                    best=max(best,s);
                }
                scores[i]=max(scores[i],best);
            }
        }
        List hits;
        for(int i=0;i<targets;i++)if(i!=id&&scores[i]){
            double diff=abs(length[i]-length[id]);
            hits.push_back({i,scores[i]-2.*length[i]-2.*min(1.,diff)});
        }
        trim(hits,limit);
        vector<int> order;
        for(auto h:hits) order.push_back(h.id);
        if((int)order.size()<min(32,limit)){
            // For example, very short queries can have no usable word.
            // Backfill with nearby lengths for the affine-gap screen.
            List reserve;
            for(int i=0;i<targets;++i)if(!scores[i]&&i!=id){
                reserve.push_back({i,-abs(length[i]-length[id])});
                if(reserve.size()>1024)trim(reserve,128);
            }
            trim(reserve,128);
            for(auto h:reserve)order.push_back(h.id);
        }
        sort(order.begin(),order.end(),[&](int a,int b){
            return db[a].len()!=db[b].len()?db[a].len()<db[b].len():a<b;
        });
        return order;
    }
};
