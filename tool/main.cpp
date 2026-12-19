#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include <unordered_set>
#include <stdexcept>
#include <omp.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
#include <cctype>
#include <unordered_map>


using namespace std;
using Byte = unsigned char;
using Seq = vector<Byte>;
constexpr int A=20, S=A+1;
const string alphabet="ARNDCQEGHILKMFPSTWYV";
struct Protein {
    string name;
    Seq x;
    int len() const { return x.size(); }
};
using Set = vector<Protein>;

Set parse(const string &path){
    ifstream in(path);
    if(!in) throw runtime_error("Cannot open "+path);
    Set data;
    unordered_set<string> used;
    string line;
    bool keep=false;
    while(getline(in,line)){
        if(!line.empty() && line[0]=='>'){
            size_t a=line.find_first_not_of(" \r\t\v\f",1);
            if(a==string::npos) throw runtime_error("Missing sequence ID");
            string id=line.substr(a,line.find_first_of(" \r\t\v\f",a)-a);
            keep=used.insert(id).second;
            if(keep) data.push_back({id,{}});
        }else if(keep){
            for(unsigned char r:line) if(!isspace(r)){
                auto c=alphabet.find(toupper(r));
                data.back().x.push_back(c==string::npos? A : c);
            }
        }
    }
    if(data.empty()) throw runtime_error("Missing FASTA records");
    return data;
}
using Matrix=array<array<float,S>,S>;

// Initial half-bit preferences. The sets deliberately overlap, so e.g.
// residues can be similar both by hydrophobicity and by size.
Matrix preferences(){
    Matrix m;
    for(auto &row:m) row.fill(-3);
    auto add=[&](const string& group, float v){
        for(char a:group) for(char b:group) m[alphabet.find(a)][alphabet.find(b)]+=v;
    };
    add("IVLMFYWAC",1.5);
    add("IVLM",3);
    add("IV",1);
    add("FYW",4);
    add("LMF",1);
    add("YH",3);
    add("AVT",1);
    add("ASGTC",1.5);
    add("NST",1.5);
    add("ST",1.5);
    add("DNEQRHK",1.5);
    add("NQDE",1.5);
    add("NDH",1);
    add("DE",2);
    add("EQK",1);
    add("RQK",1.5);
    add("RK",1.5);
    add("HQR",1);
    add("GSN",1);
    add("PSTA",1);
    for(int i=0;i<A;i++){
        char a=alphabet[i];
        int id=5;
        if(string("ALISV").find(a)!=string::npos) id=4;
        if(string("NDFYG").find(a)!=string::npos) id=6;
        if(string("PH").find(a)!=string::npos) id=8;
        if(a=='W'||a=='C') id=10;
        m[i][i]=id;
    }
    for(int i=0;i<S;i++) m[i][A]=m[A][i]=-1;
    return m;
}

// Sequence indices are stable across all stages. A hit points away from
// the owner of its list, and carries optional coordinates on each protein.
struct Hit {
    int id;
    double bit;
    // Half-open intervals in sequence coordinates.
    struct Span { int first=0,last=0; };
    Span left={},right={};
    Hit reversed(int i)const{return {i,bit,right,left};}
    bool operator<(const Hit &h) const {return bit!=h.bit?bit>h.bit:id<h.id;}
};

using List=vector<Hit>;
using Edges=vector<List>;
void trim(List& v,int cap){
    if((int)v.size()>cap){
        nth_element(v.begin(),v.begin()+cap,v.end());
        v.resize(cap);
    }
    sort(v.begin(),v.end());
}

// The work estimate is in residue pairs and includes no timing feedback.
struct Plan {
    int targets,limit,anchors;
    bool sparse;
    double sizeShift;
    Plan(const Set &db,const vector<int> &queries,int n):targets(n){
        double residues=0,queryLength=0;
        for(int i=0;i<n;++i)residues+=db[i].len();
        for(int i:queries)queryLength+=db[i].len();
        double area=residues*queryLength;
        sizeShift=max(0.,log2(n/4096.));
        limit=192+32*min(24,int(1.6*sizeShift));
        anchors=area>3.e12?1:2;
        sparse=residues>64000000||area>5.e13;
    }
};
#include "estimate.hpp"
#include "screen.hpp"
#include "refine.hpp"
#include "link.hpp"
#include "profile.hpp"

List makeLinks(int i,const List& hits,const Set&db,const vector<Feature>&features,const Model&model){
    List out;
    for(auto h:hits){
        int j=h.id;
        const auto &q=db[i],&t=db[j];
        if(scrambled(q.x,t.x))continue;
        out.push_back(forward(j,q,t,features[i],features[j],model,offset(q,t)));
    }
    // Preserve a weak candidate if every screened hit is rearranged.
    if(out.empty()&&!hits.empty())out.push_back({hits[0].id,1.});
    sort(out.begin(),out.end());
    return out;
}

Edges network(const Set&db,const vector<int>&queries,const Plan &plan){
    int n=db.size();
    auto index=make_unique<SeedIndex>(db,plan);
    auto model=adapt(queries,db,*index,plan);
    auto screen=make_unique<Screen>(db,model.quick,*index,plan);
    vector<Feature> features;
    features.reserve(n);
    for(auto &p:db)features.emplace_back(p,model);
    Edges g(n);
    vector<int> active=queries;
    vector<Byte> used(n);
    for(int i:queries)used[i]=1;
    for(int r=0;r<2;r++){
        #pragma omp parallel for schedule(dynamic)
        for(int k=0;k<(int)active.size();k++){
            int i=active[k];
            auto hits=screen->top(i,16,24);
            g[i]=makeLinks(i,hits,db,features,model);
        }
        if(r)break;
        // Select distinct extra search centers in query order.
        active.clear();
        for(int i:queries){
            int added=0;
            for(auto h:g[i]){
                if(added>=plan.anchors||h.bit<25+plan.sizeShift)break;
                if(!used[h.id]){
                    active.push_back(h.id);
                    used[h.id]=1;
                    added++;
                }
            }
        }
    }
    screen.reset();
    index.reset();
    // Symmetrize and merge duplicate edges by maximum direct score.
    Edges all(n);
    for(int i=0;i<n;i++)for(auto h:g[i]){
        all[i].push_back(h);
        all[h.id].push_back(h.reversed(i));
    }
    g.clear();
    vector<int> seen(n,-1);
    for(int i=0;i<n;i++){
        auto &v=all[i];
        stable_sort(v.begin(),v.end());
        size_t end=0;
        for(auto h:v)if(seen[h.id]!=i){
            seen[h.id]=i;
            v[end++]=h;
        }
        v.resize(end);
    }
    refineProfiles(db,features,model,all,plan);
    return all;
}

int main(int argc,char**argv){
    try{
        if(argc!=5)throw runtime_error("Expected queries.faa db.faa out.tsv threads");
        omp_set_num_threads(max(1,atoi(argv[4])));
        auto db=parse(argv[2]);
        int n=db.size();
        vector<int> queries;
        {
            unordered_map<string,int> ids;
            for(int i=0;i<n;i++)ids[db[i].name]=i;
            for(auto &q:parse(argv[1])){
                auto it=ids.find(q.name);
                if(it!=ids.end()&&db[it->second].x==q.x)queries.push_back(it->second);
                else{
                    queries.push_back(db.size());
                    db.push_back(move(q));
                }
            }
        }
        Plan plan(db,queries,n);
        auto g=network(db,queries,plan);
        FILE *fp=fopen(argv[3],"w");
        if(!fp)throw runtime_error("Cannot write output");
        diffuse(g,db,queries,plan,fp);
        const bool failed=ferror(fp);
        if(fclose(fp)||failed)throw runtime_error("Writing output failed");
    }catch(const exception &e){cerr<<e.what()<<'\n';return 1;}
    return 0;
}
