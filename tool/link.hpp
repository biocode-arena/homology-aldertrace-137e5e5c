bool scrambled(const Seq&x,const Seq&y){
    int n=x.size(),m=y.size();
    if(abs(n-m)>.18*max(n,m)||min(n,m)<8) return false;
    // Determine whether the two sequences share almost all adjacent pairs
    // but only a small part of that common vocabulary is found in order.
    int count[S*S]={};
    for(int j=1;j<n;j++) count[x[j-1]*S+x[j]]++;
    int common=0;
    for(int j=1;j<m;j++) if(--count[y[j-1]*S+y[j]]>=0) ++common;
    if(common<.82*(max(n,m)-1)) return false;
    if(x==y || min(n,m)>3000) return false;
    vector<int> prev(m);
    for(int i=1;i<n;i++){
        int d=0;
        for(int j=1;j<m;j++){
            int v=prev[j];
            if(x[i]==y[j]&&x[i-1]==y[j-1]) prev[j]=d+1;
            else prev[j]=max(v,prev[j-1]);
            d=v;
        }
    }
    return prev.back()<common*.68;
}
// Two rounds of evidence pooling. The score for a path is limited by
// its weaker link. Different intermediates vote additively after an
// exponential transform. Only the strongest path supplies coordinates.
constexpr double temperature=1.8, toll=2.6, ceiling=80.;
struct Spread {
    vector<double> via,direct,strongest;
    vector<int> touched;
    vector<Hit::Span> left,right;

    Spread(int n):via(n),direct(n),strongest(n),left(n),right(n){}

    void add(int i,double x,Hit::Span a,Hit::Span b){
        if(!via[i])touched.push_back(i);
        if(x>strongest[i]){
            strongest[i]=x;
            left[i]=a;
            right[i]=b;
        }
        via[i]+=x;
    }

    List combine(int q,const Edges &g,const Edges &base,const Set &db,const Plan &plan,bool last){
        const double cut=26+.8*plan.sizeShift;
        const int width=96+int(6*min(6.,plan.sizeShift));
        auto weight=[&](double b){
            return exp2((min(b,ceiling)-cut)/temperature);
        };
        for(auto &h:base[q])direct[h.id]=h.bit;
        for(auto &h:g[q])add(h.id,weight(h.bit),h.left,h.right);
        // If a large group of query-only nodes filled the first-round
        // neighborhood, also allow its direct database hits to compete.
        if(last && q>=plan.targets){
            for(auto &h:base[q])if(!via[h.id])add(h.id,weight(h.bit),h.left,h.right);
        }
        int count=0;
        for(auto &h:g[q]){
            if(++count>width||h.bit<cut)break;
            double x=weight(h.bit);
            int k=0;
            for(auto &e:g[h.id]){
                if(++k>width||e.bit<cut)break;
                if(e.id==q)continue;
                if(h.right.last&&e.left.last){
                    Hit::Span a=h.right,b=e.left;
                    int overlap=min(a.last,b.last)-max(a.first,b.first);
                    if(overlap<.28*min(a.last-a.first,b.last-b.first))continue;
                }
                double w=exp2(-toll/temperature)*min(x,weight(e.bit));
                add(e.id,w,h.left,e.right);
            }
        }
        List out;
        for(int i:touched){
            double d=direct[i];
            double v=log2(via[i])*temperature+cut;
            v+=max(0.,d-ceiling)+.1*min(15.,max(0.,d-cut));
            if(!last||(i<plan.targets&&db[i].name!=db[q].name)){
                out.push_back({i,v,left[i],right[i]});
            }
            strongest[i]=via[i]=direct[i]=0;
        }
        for(auto &h:base[q])direct[h.id]=0;
        touched.clear();
        trim(out,last?4000:width);
        if(last){
            while(out.size()>256&&out.back().bit<35+plan.sizeShift)out.pop_back();
            while(out.size()>64&&out.back().bit<27+plan.sizeShift)out.pop_back();
        }
        if(!last&&out.capacity()>2*out.size())out.shrink_to_fit();
        return out;
    }
};

void diffuse(const Edges&base,const Set &db,const vector<int>&qs,const Plan &plan,FILE *fp){
    int n=base.size();
    Edges one(n);
    #pragma omp parallel
    {
        Spread sp(n);
        #pragma omp for schedule(dynamic,8)
        for(int i=0;i<n;++i)if(!base[i].empty()){
            one[i]=sp.combine(i,base,base,db,plan,false);
        }

        // Each output block is written exactly once in input order.
        #pragma omp for ordered schedule(dynamic)
        for(int k=0;k<(int)qs.size();++k){
            int i=qs[k];
            auto hits=sp.combine(i,one,base,db,plan,true);
            #pragma omp ordered
            {
                for(auto &h:hits){
                    // Empirical bit scale for a 160 by 160 comparison.
                    // Length corrections have already entered the path score.
                    double bit=.58*h.bit+4.4;
                    double ev=plan.targets*160.*160.*exp2(-bit);
                    fprintf(fp,"%s\t%s\t%.10g\t%.8f\n",db[i].name.c_str(),db[h.id].name.c_str(),ev,bit);
                }
            }
        }
    }
}
