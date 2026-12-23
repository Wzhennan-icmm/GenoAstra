// A deterministic DNA marker sketch for the primate example. Requires C++17 and zlib.
// Each exact canonical 21-mer is sampled by sequence, irrespective of species.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <map>
#include <string>
#include <zlib.h>
using namespace std;
using U=uint64_t;
struct Seed { U key; unsigned pos; uint16_t chr,rev; };
static U mix(U x) { // bijective 64-bit finalizer
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
static void scan(string t,string fasta){
    ifstream input("multi/chromosomes.tsv");
    string line,name,id,chr,code;
    unsigned len;
    map<string,int> which;
    vector<unsigned> sizes,seen;
    while(getline(input,line)){
        istringstream r(line);
        if(!(r>>code>>id>>chr>>len)||code!=t)continue;
        which[id]=int(sizes.size());sizes.push_back(len);seen.push_back(0);
    }
    assert(!sizes.empty() && sizes.size()==which.size());
    gzFile in=gzopen(fasta.c_str(),"rb");assert(in);gzbuffer(in,1<<20);
    vector<Seed> seeds;seeds.reserve(28000000);
    array<int,256> base; base.fill(-1);
    int i=0;for(char b:string("ACGT")){base[b]=base[tolower(b)]=i++;}
    int ix=-1,span=0;U f=0,g=0;
    constexpr U mask=(U(1)<<42)-1;
    char buf[65536];
    while(gzgets(in,buf,sizeof(buf))){
        if(buf[0]=='>'){
            name=string(buf+1);name=name.substr(0,name.find_first_of(" \r\n\t"));
            ix=which.count(name)?which.at(name):-1;span=0;f=g=0;
            if(ix>=0)assert(!seen[ix]);
            continue;
        }
        if(ix<0)continue;
        for(char *p=buf;*p;p++){
            if(*p=='\n'||*p=='\r')continue;
            unsigned loc=++seen[ix];
            int val=base[(unsigned char)*p];if(val<0){span=0;f=g=0;continue;}
            f=((f<<2)|val)&mask;g=(g>>2)|(U(3-val)<<40);
            if(++span<21)continue;
            U key=min(f,g);
            if((mix(key)&127)==0)seeds.push_back({key,loc-20,uint16_t(ix),uint16_t(g<f)});
        }
    }
    assert(gzeof(in));int status=gzclose(in);assert(status==Z_OK && sizes==seen);
    sort(seeds.begin(),seeds.end(),[](Seed a,Seed b){return a.key<b.key;});
    ofstream out(t+".bin",ios::binary);size_t n=0;
    for(size_t j=0;j<seeds.size();j++){
        if((j&&seeds[j-1].key==seeds[j].key)||(j+1<seeds.size()&&seeds[j+1].key==seeds[j].key))continue;
        out.write((char*)&seeds[j],sizeof(Seed));n++;
    }
    out.close();assert(out && n>1000000);
    ofstream qc("markers/"+t+".counts");
    qc<<t<<'\t'<<sizes.size()<<'\t'<<seeds.size()<<'\t'<<n<<'\n';
    cout<<"VERIFY "<<t<<" "<<sizes.size()<<" "<<seeds.size()<<" "<<n<<endl;
}
struct Run { unsigned x0=0,x1=0,y0=0,y1=0,count=0; };
struct Hit {unsigned x,y; uint16_t a,b,rev;};
static void pairs(string a,string b,const vector<Seed>&A,const vector<Seed>&B){
    size_t i=0,j=0;
    vector<Hit> hits;
    while(i<A.size() && j<B.size()){
        if(A[i].key<B[j].key){i++;continue;}
        if(A[i].key>B[j].key){j++;continue;}
        const auto &x=A[i++],&y=B[j++];
        hits.push_back({x.pos,y.pos,x.chr,y.chr,uint16_t(x.rev^y.rev)});
    }
    // Use collinear seed runs within 25 kb reference bins. Every pair uses
    // its own two sketches; no third taxon is required to place an anchor.
    sort(hits.begin(),hits.end(),[](const Hit &x,const Hit &y){
        if(x.a!=y.a)return x.a<y.a;
        if(x.b!=y.b)return x.b<y.b;
        if(x.rev!=y.rev)return x.rev<y.rev;
        return x.x<y.x;
    });
    string prefix="markers/"+a+"_"+b;
    gzFile f=gzopen((prefix+".runs.gz").c_str(),"wb2");assert(f);
    size_t k=0,n=0;
    while(k<hits.size()){
        const Hit &p=hits[k++];
        Run r{p.x,p.x,p.y,p.y,1};
        while(k<hits.size()){
            const Hit &s=hits[k];
            if(s.a!=p.a||s.b!=p.b||s.rev!=p.rev||(s.x-1)/25000!=(p.x-1)/25000)break;
            const int dx=int(s.x)-int(r.x1),dy=p.rev?int(r.y1)-int(s.y):int(s.y)-int(r.y1);
            if(dy<=0 || abs(dx-dy)>min(5000,250+dx/2))break;
            r.x1=s.x;r.y1=s.y;r.count++;k++;
        }
        if(r.count>=3 && r.x1-r.x0>=1000 && abs(int(r.y1)-int(r.y0))>=1000){
            int wrote=gzprintf(f,"%d\t%u\t%u\t%d\t%u\t%u\t%d\t%u\n",p.a,r.x0,r.x1+20,p.b,min(r.y0,r.y1),max(r.y0,r.y1)+20,p.rev,r.count);
            assert(wrote>0);n++;
        }
    }
    int status=gzclose(f);assert(status==Z_OK && n>2000);
    ofstream out(prefix+".counts");out<<a<<'\t'<<b<<'\t'<<hits.size()<<'\t'<<n<<'\n';
    printf("PAIR %s %s %zu %zu\n",a.c_str(),b.c_str(),hits.size(),n);fflush(stdout);
}
int main(int argc,char **argv){
    if(argc==4 && string(argv[1])=="scan"){scan(argv[2],argv[3]);return 0;}
    const int taxa=argc-1;
    if(taxa<2) return 2;
    // Additional deterministic thinning only for the multi-genome intersection.
    // All pairwise chains always use the original 1/128 sketch.
    const char *option=getenv("GENOASTRA_JOINT_DENOMINATOR");
    const U sampling=option?stoull(option):128;
    if(sampling<128 || (sampling&(sampling-1))) return 3;
    vector<vector<Seed>> db(taxa);vector<size_t> off(taxa);
    for(int i=0;i<taxa;i++){
        ifstream in(string(argv[i+1])+".bin",ios::binary|ios::ate);
        size_t size=in.tellg();assert(size%sizeof(Seed)==0&&size>16000000);
        db[i].resize(size/sizeof(Seed));in.seekg(0);in.read((char*)db[i].data(),size);assert(in);
    }
    gzFile f=gzopen("markers/common.tsv.gz","wb3");assert(f);
    size_t count=0;
    for(const auto &seed:db[0]){
        bool shared=true;
        for(int i=1;i<taxa;i++){
            auto &j=off[i];auto &v=db[i];
            while(j<v.size()&&v[j].key<seed.key)j++;
            if(j==v.size()||v[j].key!=seed.key){shared=false;break;}
        }
        if(shared && (mix(seed.key)&(sampling-1))==0){
            gzprintf(f,"%llu",(unsigned long long)seed.key);
            for(int i=0;i<taxa;i++){
                const auto &s=i==0?seed:db[i][off[i]];
                gzprintf(f,"\t%u:%u:%u",s.chr,s.pos,s.rev);
            }
            gzprintf(f,"\n");count++;
        }
    }
    int status=gzclose(f);assert(status==Z_OK);
    cout<<"PASS unique across "<<taxa<<" at 1/"<<sampling<<": "<<count<<endl;
    vector<pair<int,int>> todo;
    for(int i=0;i<taxa;i++)for(int j=i+1;j<taxa;j++)todo.emplace_back(i,j);
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<int(todo.size());k++){
        auto [i,j]=todo[k];pairs(argv[i+1],argv[j+1],db[i],db[j]);
    }
}
