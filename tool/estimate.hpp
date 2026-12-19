using Freq=array<double,S>;
struct Model {
    Freq bg={};
    Matrix ratio, quick;
};
Matrix balance(Matrix r,const Freq&bg){
    // Symmetric iterative rescaling to restore the input marginals.
    for(int k=0;k<20;k++){
        Freq scale;
        for(int i=0;i<A;i++){
            double v=0;
            for(int j=0;j<A;j++) v+=r[i][j]*bg[j];
            scale[i]=1/sqrt(v);
        }
        for(int i=0;i<A;i++) for(int j=0;j<A;j++) r[i][j]*=scale[i]*scale[j];
    }
    for(int i=0;i<S;i++) r[i][A]=r[A][i]=0.8;
    return r;
}
Model initial(const Set& db){
    Model mod;
    for(auto &p:db) for(int a:p.x) mod.bg[a]++;
    double sum=0;
    for(int i=0;i<A;i++) sum+=mod.bg[i]+100;
    for(int i=0;i<A;i++) mod.bg[i]=(mod.bg[i]+100)/sum;
    mod.quick=preferences();
    Matrix r=mod.quick;
    for(auto &row:r) for(auto &v:row) v=exp2(v*0.45);
    mod.ratio=balance(r,mod.bg);
    return mod;
}
struct Count {
    double total=0;
    array<Freq,S> data={};
    void add(int i,int j,double w){
        if(i==A||j==A) return;
        total+=w;
        data[i][j]+=0.5*w;
        data[j][i]+=0.5*w;
    }
};

struct Cell {double m,x,y;};
// Forward/backward expected amino acid pair counts for related sequence pairs.
template<class Add>
bool posterior(const Protein &q,const Protein &t,const Matrix &r,Add add){
    int n=q.len(),m=t.len();
    constexpr double open=.024, ext=.7, join=1-2*open, go=open*(1-ext);
    // Only match values need to survive the forward pass.
    thread_local vector<double> dp;
    dp.resize(n*m);
    vector<Cell> f(m+1);
    double z=0;
    for(int i=1;i<=n;i++){
        Cell d={};
        for(int j=1;j<=m;j++){
            Cell prev=f[j];
            double match=(1+join*d.m+d.x+d.y)*r[q.x[i-1]][t.x[j-1]];
            z+=match;
            dp[(i-1)*m+j-1]=match;
            f[j]={match,go*prev.m+ext*prev.x,go*f[j-1].m+ext*f[j-1].y};
            d=prev;
        }
        if(z>1.e255) return false;
    }
    if(z<=0) return false;
    vector<Cell> b(m+2);
    for(int i=n;i>=1;--i){
        Cell diag={};
        for(int j=m;j>=1;--j){
            auto next=b[j];
            double tail=1+join*diag.m+diag.x+diag.y;
            b[j]={tail*r[q.x[i-1]][t.x[j-1]],go*next.m+ext*next.x,go*b[j+1].m+ext*b[j+1].y};
            diag=next;
            add(i-1,j-1,dp[(i-1)*m+j-1]*tail/z);
        }
    }
    return true;
}

// Shrink pair odds towards the original chemical preferences, then
// normalize. All input-derived values exist only during this run.
Model update(Model prior,const vector<Count>&counts){
    constexpr double mass=10000;
    auto &bg=prior.bg;
    array<Freq,S> data={};
    Freq marg={};
    double total=0;
    for(auto &c:counts){
        total+=c.total;
        for(int a=0;a<A;++a) for(int b=0;b<A;++b){
            data[a][b]+=c.data[a][b];
            marg[a]+=c.data[a][b];
        }
    }
    Matrix r{};
    for(int a=0;a<A;++a) for(int b=0;b<A;++b){
        double obs=marg[a]*marg[b]/max(1.,total);
        double pseudo=mass*bg[a]*bg[b];
        r[a][b]=(data[a][b]+pseudo*prior.ratio[a][b])/(obs+pseudo);
    }
    prior.ratio=balance(r,bg);
    for(int a=0;a<S;a++) for(int b=0;b<S;b++) prior.quick[a][b]=log2(prior.ratio[a][b])*2.05-0.15;
    return prior;
}
