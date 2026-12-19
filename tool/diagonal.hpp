// Eight-row wavefront. Within a vector, lane k of step j is the cell at
// (origin+k,j-k). A cyclic shift and one boundary insertion give the next
// row its vertical input. The matched and both types of gap paths contribute
// to a single value passed along the diagonal.
using Vec=__m256;
static inline Vec feed(Vec v,float x){
    return _mm256_blend_ps(_mm256_permutevar8x32_ps(v,_mm256_setr_epi32(7,0,1,2,3,4,5,6)),_mm256_set1_ps(x),1);
}
static inline float tail(Vec v){return _mm_cvtss_f32(_mm_shuffle_ps(_mm256_extractf128_ps(v,1),_mm256_extractf128_ps(v,1),255));}
struct Boundary { float diagonal,gap,longGap; };
template<bool trace,bool rev>
End stripe(const Seq &q,const Seq &t,const Feature &fq,const Feature &ft,const Odds&r){
    int n=q.size(),m=t.size();
    thread_local vector<Boundary> edge;
    thread_local vector<int> ids;
    thread_local vector<float> entry,exitw;
    edge.assign(m+16,{});
    ids.resize(m+16);
    entry.resize(m+16);
    exitw.resize(m+16);
    // A sentinel residue at both ends masks incomplete diagonals.
    for(int j=-8;j<m+8;j++){
        bool valid=(j>=0&&j<m);
        ids[m+7-j]=valid?t[rev?m-1-j:j]:S;
        entry[m+7-j]=valid?ft.end[j]:0;
        exitw[m+7-j]=valid?ft.end[m-1-j]:0;
    }
    constexpr int R=S+1;
    alignas(32) float table[R*R]={};
    for(int a=0;a<S;a++)for(int b=0;b<S;b++)table[a*R+b]=r[a][b];
    const Vec op=_mm256_set1_ps(par.o*(1-par.e)),op2=_mm256_set1_ps(par.o2*(1-par.e2));
    const Vec ext=_mm256_set1_ps(par.e),ext2=_mm256_set1_ps(par.e2);
    const Vec join=_mm256_set1_ps((1-2*(par.o+par.o2))*exp2(par.shift));
    float z=1,peak=0,start=1;
    int qi=n,tj=m,rowscale=0;
    for(int i=0;i<n;i+=8){
        alignas(32) int idx[8];
        alignas(32) float fw[8],bw[8];
        for(int k=0;k<8;k++){
            int u=i+k;
            idx[k]=R*(u<n?q[rev?n-1-u:u]:S);
            fw[k]=u<n?par.start*start*fq.end[u]:0;
            bw[k]=u<n?par.start*fq.end[n-1-u]:0;
        }
        V base=_mm256_load_si256((V*)idx);
        Vec first=_mm256_load_ps(fw),last=_mm256_load_ps(bw);
        Vec diag={},prev={},dx={},dy={},gx={},gy={},total={},mx={},pos={};
        Vec one=_mm256_set1_ps(start);
        for(int j=0;j<m+7;++j){
            int x=m+7-j;
            V loc=_mm256_add_epi32(base,_mm256_loadu_si256((V*)(ids.data()+x)));
            Vec a=_mm256_i32gather_ps(table,loc,4);
            // Boundary entries j and j-7 never overlap in the same step.
            auto north=edge[j+7];
            dy=feed(dy,north.gap);
            gy=feed(gy,north.longGap);
            Vec sub=one+first*_mm256_loadu_ps(entry.data()+x);
            Vec h=a*(diag+sub);
            Vec h_end=h*( _mm256_set1_ps(1)+last*_mm256_loadu_ps(exitw.data()+x));
            total+=h_end;
            if(trace){
                pos=_mm256_blendv_ps(pos,_mm256_set1_ps(j),_mm256_cmp_ps(h_end,mx,_CMP_GT_OQ));
                mx=_mm256_max_ps(mx,h_end);
            }
            Vec down=op*h+ext*dy;
            Vec down2=op2*h+ext2*gy;
            Vec next=h*join+(dx+dy)+(gx+gy);
            dx=op*h+ext*dx;
            gx=op2*h+ext2*gx;
            edge[j]={tail(next),tail(down),tail(down2)};
            dy=down;
            gy=down2;
            diag=feed(prev,north.diagonal);
            prev=next;
        }
        for(int k=0;k<8;k++){
            z+=total[k];
            if(trace&&mx[k]>peak){
                peak=mx[k];
                qi=i+k+1;tj=int(pos[k])-k+1;
            }
        }
        for(int k=m+7;k<m+14;k++)edge[k]={};
        if(z>0x1p30f){
            for(auto&b:edge){
                b.diagonal*=0x1p-56f;
                b.gap*=0x1p-56f;
                b.longGap*=0x1p-56f;
            }
            z*=0x1p-56f;
            peak*=0x1p-56f;
            rowscale+=56;
            start=rowscale>112?0:start*0x1p-56f;
        }
    }
    return {log2(z)+rowscale,qi,tj};
}
