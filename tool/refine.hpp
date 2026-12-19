// Forward sum of local path weights with two geometric gap lengths.
// A narrow gap accounts for short indels, a broad one for longer inserts.
struct Alignment {
    static constexpr double o=.024, e=.7, o2=.002, e2=.95;
    static constexpr double shift=.035, start=.8, comp=.4;
};
constexpr Alignment par{};
double offset(const Protein &q,const Protein &t){
    double x=log2((q.len()+10)/160.),y=log2((t.len()+10)/160.);
    return 1-1.2*(x+y)-2.5*min(.9,abs(x-y));
}
struct Feature{
    vector<double> end;
    struct Spacing {int prev=-1,next=-1;};
    vector<Spacing> c;
    bool rich=false;
    double bias[S]{};
    Feature(const Protein &p,const Model&mod){
        end.reserve(p.len());
        Freq f{};
        double len=p.len();
        double scale=.06*(len+40);
        for(int i=0;i<len;i++){
            end.push_back(exp(-i/scale)*len/scale+.3);
            f[p.x[i]]++;
        }
        rich=f[4]>=max(4.,.055*len);
        if(rich){
            c.resize(p.len());
            int last=-1;
            for(int i=0;i<p.len();i++)if(p.x[i]==4){
                if(last>=0){
                    c[i].prev=i-last;
                    c[last].next=i-last;
                }
                last=i;
            }
        }
        for(int a=0;a<S;a++){
            for(int b=0;b<A;b++) bias[a]+=f[b]*(mod.ratio[a][b]-1);
            bias[a]/=(len+100.);
        }
    }
};
// When both proteins are cysteine-rich, reward similar spacing to the
// preceding and following cysteines in addition to the residue match.
double motif(int d,int e){
    if(d<0||e<0) return d==e?.6:-.6;
    if(d==e)return d<=3?1.4:1.;
    if(min(d,e)==1)return -1.7;
    if(abs(d-e)<=1)return .2;
    return max(-1.,.25-abs(log2((double)d/e)));
}
double spacing(const Feature &fq,const Feature &ft,int i,int j){
    auto a=fq.c[i],b=ft.c[j];
    return exp2(-.5+1.2*(motif(a.prev,b.prev)+motif(a.next,b.next)));
}
struct Wide {double m,x,y,l,r;};
struct End {double score; int i,j;};

using Odds=array<Freq,S>;
template<bool trace,bool rev>
End partition(const Seq &q,const Seq &t,const Feature &fq,const Feature &ft,const Odds &r){
    int n=q.size(),m=t.size();
    double go=par.o*(1-par.e),go2=par.o2*(1-par.e2),join=(1-2*(par.o+par.o2))*exp2(par.shift);
    thread_local vector<Wide> state;
    state.assign(m+1,{});
    double z=1,maxrow=0;
    int qi=n,tj=m;
    int rowscale=0;
    double start=1;
    for(int i=1;i<=n;i++){
        Wide d={};
        double first=par.start*fq.end[i-1],last=par.start*fq.end[n-i];
        const int pos=rev?n-i:i-1;
        auto &row=r[q[pos]];
        bool specific=fq.rich&&ft.rich&&q[pos]==4;
        double acc=0,acc2=0;
        for(int j=1;j<=m;j++){
            auto b=state[j],l=state[j-1];
            double match=(start*(1+first*ft.end[j-1])+join*d.m+(d.x+d.y)+(d.l+d.r))*row[t[rev?m-j:j-1]];
            int site=rev?m-j:j-1;
            if(specific&&t[site]==4)match*=spacing(fq,ft,pos,site);
            acc+=match;
            acc2+=match*ft.end[m-j];
            state[j]={match,go*b.m+par.e*b.x,go*l.m+par.e*l.y,go2*b.m+par.e2*b.l,go2*l.m+par.e2*l.r};
            d=b;
        }
        double w=acc+last*acc2;
        z+=w;
        if(trace&&w>maxrow){
            maxrow=w;qi=i;
            double high=0;
            for(int j=1;j<=m;j++){
                double val=state[j].m*(1+last*ft.end[m-j]);
                if(val>high){high=val;tj=j;}
            }
        }
        if(z>1.e230){
            for(auto &c:state){c.m*=0x1p-550;c.x*=0x1p-550;c.y*=0x1p-550;c.l*=0x1p-550;c.r*=0x1p-550;}
            z*=0x1p-550;maxrow*=0x1p-550;start*=0x1p-550;
            rowscale+=550;
        }
    }
    return {log2(z)+rowscale,qi,tj};
}

#ifdef __AVX2__
#include "diagonal.hpp"
#endif
template<bool trace,bool rev>
End calculate(const Seq &q,const Seq &t,const Feature &fq,const Feature &ft,const Odds&r){
#ifdef __AVX2__
    if(!(fq.rich&&ft.rich)){
        End x=stripe<trace,rev>(q,t,fq,ft,r);
        if(isfinite(x.score)) return x;
    }
#endif
    return partition<trace,rev>(q,t,fq,ft,r);
}

Hit forward(int id,const Protein &q,const Protein &t,const Feature &fq,const Feature &ft,const Model &mod,double offset){
    Odds r;
    Freq corrQ;
    for(int b=0;b<S;b++)corrQ[b]=exp(-par.comp*fq.bias[b]);
    for(int a=0;a<S;a++){
        double corr=exp(-par.comp*ft.bias[a]);
        for(int b=0;b<S;b++){
            double x=mod.ratio[a][b];
            x=.1+.9*x;
            x*=corr*corrQ[b];
            r[a][b]=x;
        }
    }
    const int n=q.len(),m=t.len();
    bool trace=max(n,m)>=200;
    auto end=trace?calculate<true,false>(q.x,t.x,fq,ft,r):calculate<false,false>(q.x,t.x,fq,ft,r);
    Hit h={id,end.score+offset};
    if(trace&&h.bit>=24.5){
        auto back=calculate<true,true>(q.x,t.x,fq,ft,r);
        int x=n-back.i,y=m-back.j;
        if(end.i-x>6&&end.j-y>6){
            h.left={x,end.i};h.right={y,end.j};
            double cov=min(1.,(min(end.i-x,end.j-y)+5.)/(min(n,m)+5.));
            h.bit+=.75*log2(cov);
        }
    }
    return h;
}
