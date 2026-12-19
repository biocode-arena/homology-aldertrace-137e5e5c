// Weighted residue columns from soft alignments to strong neighbors.
// The raw column mixes in the sequence itself. Its projection to target
// residues adds a small depth-dependent component for conserved identities.
using Column=array<float,24>;
struct Profile{
    vector<Column> obs;
    vector<Column> expected;
    vector<float> wt;
    Profile(){}
    Profile(const Protein &p,const List &edges,const Set &db,const Model &model,double cut){
        int n=p.len(),depth=0;
        for(auto h:edges){
            const auto &t=db[h.id];
            if(h.bit<cut||depth>=6) break;
            if(n*1LL*t.len()>1200000||h.bit>36+1.2*min(n,t.len())) continue;
            if(obs.empty()){
                obs.resize(n); expected.resize(n);wt.resize(n);
            }
            if(add(p,t,model.ratio,min(1.,(h.bit-cut+1)/6)))depth++;
        }
        if(!depth){*this=Profile();return;}
        for(int i=0;i<n;++i){
            double fill=.95*wt[i]/(wt[i]+1);
            double md=.13*sqrt(wt[i]/(wt[i]+2.));
            for(int a=0;a<S;a++){
                obs[i][a]=obs[i][a]*.95/(wt[i]+1)+(a==p.x[i])*(1-fill);
            }
            for(int b=0;b<S;b++){
                double r=0;
                for(int a=0;a<S;a++) r+=model.ratio[a][b]*obs[i][a];
                expected[i][b]=(b==A?r:(1-md)*r+md*obs[i][b]/model.bg[b]);
            }
        }
    }
    bool add(const Protein &q,const Protein&t,const Matrix&r,double weight){
        return posterior(q,t,r,[&](int i,int j,double p){
            float v=weight*p;
            obs[i][t.x[j]]+=v;
            wt[i]+=v;
        });
    }
};
double profForward(const Protein &q,const Protein &t,const Feature &fq,const Feature &ft,const Profile &pq,const Profile &pt){
    int n=q.len(),m=t.len();
    double go=par.o*(1-par.e),go2=par.o2*(1-par.e2),join=(1-2*(par.o+par.o2))*exp2(par.shift);
    vector<Wide> state(m+1);
    vector<float> weights(m),row(m);
    double z=1;
    for(int j=0;j<m;++j) weights[j]=exp(-par.comp*fq.bias[t.x[j]]);
    for(int i=1;i<=n;i++){
        Wide d={};
        double first=par.start*fq.end[i-1],last=par.start*fq.end[n-i];
        double acc=0,acc2=0;
        if(pt.obs.empty())for(int j=0;j<m;j++)row[j]=pq.expected[i-1][t.x[j]];
        else for(int j=0;j<m;j++){
            float a=0,b=0;
            for(int k=0;k<24;++k){
                a+=pq.expected[i-1][k]*pt.obs[j][k];
                b+=pq.obs[i-1][k]*pt.expected[j][k];
            }
            row[j]=.5f*(a+b);
        }
        double w=exp(-par.comp*ft.bias[q.x[i-1]]);
        for(int j=1;j<=m;j++){
            auto b=state[j],l=state[j-1];
            double x=w*row[j-1]*weights[j-1];
            double match=((1+first*ft.end[j-1])+join*d.m+(d.x+d.y)+(d.l+d.r))*x;
            if(fq.rich&&ft.rich&&q.x[i-1]==4&&t.x[j-1]==4)match*=spacing(fq,ft,i-1,j-1);
            acc+=match;
            acc2+=match*ft.end[m-j];
            state[j]={match,go*b.m+par.e*b.x,go*l.m+par.e*l.y,go2*b.m+par.e2*b.l,go2*l.m+par.e2*l.r};
            d=b;
        }
        z+=acc+last*acc2;
        if(z>1.e280) return 932;
    }
    return log2(z);
}
void refineProfiles(const Set&db,const vector<Feature>&ft,const Model&model,Edges&g,const Plan&plan){
    int n=db.size();
    vector<Profile> prof(n);
    const double cut=42+plan.sizeShift;
    // Bound memory for dense profile columns on very large inputs.
    vector<int> use;
    size_t space=0;
    for(int i=0;i<n;i++){
        if(g[i].empty()||g[i][0].bit<cut)continue;
        if(space+db[i].len()>12000000)break;
        space+=db[i].len();
        use.push_back(i);
    }
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<(int)use.size();k++){
        int i=use[k];
        prof[i]=Profile(db[i],g[i],db,model,cut);
    }
    // A pair is evaluated from just one end. Profiles are now fixed, so
    // reciprocal entries can be updated by the same worker. Locate these
    // entries with a binary search instead of rescanning high-degree lists.
    #pragma omp parallel for schedule(dynamic,32)
    for(int i=0;i<n;++i){
        sort(g[i].begin(),g[i].end(),[](const Hit &a,const Hit &b){return a.id<b.id;});
    }
    #pragma omp parallel for schedule(dynamic)
    for(int i=0;i<n;i++){
        if(prof[i].obs.empty())continue;
        for(auto &h:g[i]){
            int j=h.id;
            if(i>j&&!prof[j].obs.empty())continue;
            if(h.bit>75||h.bit<22+.65*plan.sizeShift)continue;
            if(db[i].len()*1LL*db[j].len()>1200000)continue;
            double v=profForward(db[i],db[j],ft[i],ft[j],prof[i],prof[j]);
            double bit=v+offset(db[i],db[j]);
            auto reverse=lower_bound(g[j].begin(),g[j].end(),i,
                       [](const Hit &x,int target){return x.id<target;});
            h.bit=.35*h.bit+.65*bit;
            reverse->bit=h.bit;
        }
    }
    #pragma omp parallel for schedule(dynamic,32)
    for(int i=0;i<n;i++)sort(g[i].begin(),g[i].end());
}
