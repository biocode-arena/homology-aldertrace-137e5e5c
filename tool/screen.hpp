// Groups contain targets of similar lengths. A vector lane carries one
// independent alignment across an entire group.
#ifdef __AVX2__
constexpr int L=32;
using V=__m256i;
struct Slot { V h,f; };
#else
constexpr int L=1;
#endif
struct alignas(L) Block { int8_t lane[L]; };

struct Panel {
    int n;
    vector<Block> rows;
    Panel(const Set &db,const vector<int> &order,int start,int size,const Matrix &m){
        n=db[order[start+size-1]].len();
        rows.resize(S*n);
#ifdef __AVX2__
        thread_local vector<Block> symbols;
        symbols.resize(n);
        for(int k=0;k<L;k++){
            int len=0;
            if(k<size){
                const auto &p=db[order[start+k]];
                len=p.len();
                for(int j=0;j<len;j++) symbols[j].lane[k]=p.x[j];
            }
            for(int j=len;j<n;j++) symbols[j].lane[k]=S;
        }
        for(int a=0;a<S;a++){
            Block table;
            for(int b=0;b<L;b++)table.lane[b]=b<S?m[a][b]:-80;
            V lo=_mm256_broadcastsi128_si256(_mm_load_si128((const __m128i*)table.lane));
            V hi=_mm256_broadcastsi128_si256(_mm_load_si128((const __m128i*)(table.lane+16)));
            for(int j=0;j<n;++j){
                V v=_mm256_load_si256((const V*)&symbols[j]);
                V sc=_mm256_blendv_epi8(_mm256_shuffle_epi8(lo,v),_mm256_shuffle_epi8(hi,v),
                                        _mm256_cmpgt_epi8(v,_mm256_set1_epi8(15)));
                _mm256_store_si256((V*)&rows[a*n+j],sc);
            }
        }
#else
        for(int a=0;a<S;++a) for(int j=0;j<n;j++) rows[n*a+j].lane[0]=m[a][db[order[start]].x[j]];
#endif
    }
#ifdef __AVX2__
    // Fuse R query rows. For a column, up and f come from the row above,
    // diag[r] is its preceding match cell, and e[r] is a horizontal gap.
    // The signed byte -128 represents a local score of zero.
    template<int R>
    V advance(Slot* state,const Byte* q,V best) const {
        V low=_mm256_set1_epi8(-128);
        V op=_mm256_set1_epi8(11),ext=_mm256_set1_epi8(1);
        V diag[R],e[R];
        const Block *score[R];
        for(int r=0;r<R;r++){
            score[r]=rows.data()+n*q[r];
            diag[r]=e[r]=low;
        }
        for(int j=0;j<n;++j){
            V up=state[j].h,f=state[j].f;
            for(int r=0;r<R;r++){
                V sub=_mm256_load_si256((const V*)(score[r]+j));
                V v=_mm256_adds_epi8(diag[r],sub);
                diag[r]=up;
                up=_mm256_max_epi8(v,_mm256_max_epi8(e[r],f));
                best=_mm256_max_epi8(best,up);
                V next=_mm256_subs_epi8(up,op);
                f=_mm256_max_epi8(_mm256_subs_epi8(f,ext),next);
                e[r]=_mm256_max_epi8(_mm256_subs_epi8(e[r],ext),next);
            }
            state[j]={up,f};
        }
        return best;
    }
    template<int R>
    V along(V *state,const Byte* q,V best)const{
        V zero=_mm256_set1_epi8(-128);
        V diag[R];
        const Block *profile[R];
        for(int r=0;r<R;r++){
            diag[r]=zero;
            profile[r]=rows.data()+n*q[r];
        }
        for(int j=0;j<n;j++){
            V a=state[j];
            for(int r=0;r<R;r++){
                V incoming=diag[r];
                diag[r]=a;
                a=_mm256_adds_epi8(incoming,_mm256_load_si256((const V*)(profile[r]+j)));
                best=_mm256_max_epi8(best,a);
            }
            state[j]=a;
        }
        return best;
    }
    void diagonal(const Seq &q,Byte* out)const{
        V zero=_mm256_set1_epi8(-128),best=zero;
        thread_local vector<Block> tmp;
        tmp.resize(n);
        V *state=(V*)tmp.data();
        for(int j=0;j<n;++j)state[j]=zero;
        int i=0,l=q.size();
        for(;i+6<=l;i+=6)best=along<6>(state,&q[i],best);
        for(;i<l;i++)best=along<1>(state,&q[i],best);
        _mm256_storeu_si256((V*)out,_mm256_xor_si256(best,zero));
    }
    void compute(const Seq &q,Byte* out) const {
        V low=_mm256_set1_epi8(-128),best=low;
        thread_local vector<Slot> state;
        state.assign(n,{low,low});
        int l=q.size(),i=0;
        for(;i+3<=l;i+=3) best=advance<3>(state.data(),&q[i],best);
        for(;i<l;i++) best=advance<1>(state.data(),&q[i],best);
        _mm256_storeu_si256((V*)out,_mm256_xor_si256(best,low));
    }
#else
    void diagonal(const Seq &q,Byte*out)const{
        vector<int> h(n+1);
        int best=0;
        for(int a:q){
            int d=0;
            for(int j=1;j<=n;++j){
                int old=h[j];
                h[j]=max(0,d+rows[a*n+j-1].lane[0]);
                d=old;
                best=max(best,h[j]);
            }
        }
        *out=min(255,best);
    }
    void compute(const Seq &q,Byte* out) const {
        vector<int> h(n+1),f(n+1);
        int best=0;
        for(int a:q){
            int e=0,d=0;
            for(int j=1;j<=n;++j){
                int old=h[j];
                f[j]=max(f[j]-1,old-11);
                e=max(e-1,h[j-1]-11);
                h[j]=max(max(0,d+rows[a*n+j-1].lane[0]),max(e,f[j]));
                d=old;
                best=max(best,h[j]);
            }
        }
        *out=min(best,255);
    }
#endif
};
#include "words.hpp"
struct Screen{
    const Set& db;
    vector<int> order;
    vector<Panel> blocks;
    vector<double> length;
    Matrix m;
    const SeedIndex &index;
    const Plan &plan;
    Screen(const Set &db,Matrix matrix,const SeedIndex& index,const Plan &plan)
          :db(db),m(matrix),index(index),plan(plan){
        for(auto &row:m)for(auto &v:row)v=clamp(round(v),-40.f,40.f);
        for(auto &t:db)length.push_back(log2((t.len()+10)/160.));
        if(plan.sparse)return;
        for(int i=0;i<plan.targets;i++)order.push_back(i);
        stable_sort(order.begin(),order.end(),[&](int i,int j){return db[i].len()<db[j].len();});
        for(int i=0;i<plan.targets;i+=L){
            blocks.emplace_back(db,order,i,min(L,plan.targets-i),m);
        }
    }
    vector<int> diagonalSearch(int i) const {
        const int limit=plan.limit;
        vector<Byte> scores(order.size()+L);
        for(int j=0;j<(int)blocks.size();++j)blocks[j].diagonal(db[i].x,scores.data()+j*L);
        List candidates;
        double l=length[i];
        double threshold=-100;
        for(int j=0;j<(int)order.size();++j)if(order[j]!=i){
            int id=order[j];
            double v=.42*scores[j]-length[id]-min(1.,abs(l-length[id]));
            if(scores[j]==255)v=107.-2*abs(l-length[id]);
            if(v>=threshold)candidates.push_back({j,v});
            if((int)candidates.size()>=3*limit){
                trim(candidates,limit);
                threshold=candidates.back().bit;
            }
        }
        trim(candidates,limit);
        sort(candidates.begin(),candidates.end(),[](Hit a,Hit b){return a.id<b.id;});
        vector<int> hits;
        for(auto h:candidates)hits.push_back(order[h.id]);
        return hits;
    }

    // Local alignment with affine gaps inside the candidate set. Both
    // screening steps saturate at 255. Later passes rescore from scratch.
    List top(int i,int k,int extra=0)const{
        bool filter=plan.sparse||plan.targets>plan.limit;
        vector<int> list;
        if(plan.sparse)list=index.shortlist(i,plan.limit,m,length);
        else if(filter)list=diagonalSearch(i);
        const auto &selection=filter?list:order;
        vector<Byte> scores(selection.size()+L);
        if(filter){
            int size=list.size();
            for(int j=0;j<size;j+=L){
                Panel temp(db,list,j,min(size-j,L),m);
                temp.compute(db[i].x,scores.data()+j);
            }
        }else{
            for(int j=0;j<(int)blocks.size();++j)blocks[j].compute(db[i].x,scores.data()+j*L);
        }
        List hit;
        for(int j=0;j<(int)selection.size();++j){
            int id=selection[j];
            if(id==i||db[id].name==db[i].name)continue;
            double v=.385*scores[j]+4.6-length[id];
            if(scores[j]==255)v=103.-2*abs(length[i]-length[id]);
            hit.push_back({id,v});
        }
        trim(hit,k+extra);
        while((int)hit.size()>k&&hit.back().bit<25+length[i]+.6*plan.sizeShift)hit.pop_back();
        return hit;
    }
};

Model adapt(const vector<int>&qs,const Set &db,const SeedIndex&index,const Plan&plan){
    Model prior=initial(db),model=prior;
    int count=min(96,(int)qs.size());
    vector<List> pairs(count);
    Screen screen(db,prior.quick,index,plan);
    const double cutoff=24+.75*plan.sizeShift;
    for(int it=0;it<2;++it){
        vector<Count> all(count);
        #pragma omp parallel for schedule(dynamic)
        for(int k=0;k<count;++k){
            int i=qs[k*qs.size()/count];
            const auto &q=db[i];
            if(!it)pairs[k]=screen.top(i,24);
            int n=0;
            for(auto h:pairs[k])if(h.bit>cutoff&&db[h.id].len()*1LL*q.len()<1000000)n++;
            const double weight=1/sqrt(max(n/5.,1.));
            for(auto h:pairs[k]){
                const auto &t=db[h.id];
                if(h.bit<cutoff||t.len()*1LL*q.len()>=1000000)continue;
                if(q.x==t.x||h.bit>35+.85*min(q.len(),t.len()))continue;
                posterior(q,t,model.ratio,[&](int x,int y,double p){
                    all[k].add(q.x[x],t.x[y],weight*p);
                });
            }
        }
        // Sum expected counts in sample order regardless of scheduling.
        model=update(prior,all);
    }
    return model;
}
