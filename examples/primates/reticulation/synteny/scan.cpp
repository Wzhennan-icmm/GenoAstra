// Sample canonical exact 21-mers in the whole assembly, including unplaced DNA.
// Intermediate records are local little-endian Linux/x86-64 files only.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>
using namespace std;
struct Hit { uint64_t key; uint32_t seq, position; };
static_assert(sizeof(Hit)==16);
uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x = (x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
int main(int argc,char**argv) {
    if(argc!=3) return 2;
    string prefix=argv[2];
    gzFile fp=gzopen(argv[1],"rb");
    if(!fp) return 3;
    gzbuffer(fp,1024*1024);
    ofstream ids(prefix+".seq"),out(prefix+".idx",ios::binary);
    int lookup[256];
    fill_n(lookup,256,-1);
    for(int i=0;i<4;i++) lookup[int("ACGT"[i])]=lookup[int("acgt"[i])]=i;
    vector<Hit> hits;
    hits.reserve(27000000);
    char buf[65536];
    uint64_t x=0,y=0;
    uint32_t pos=0,seq=0,good=0;
    string h;
    auto record=[&](){ if(seq) ids<<seq<<'\t'<<pos<<'\t'<<h<<'\n'; };
    while(gzgets(fp,buf,sizeof(buf))) {
        if(buf[0]=='>') {
            record();
            h=buf+1;
            if(h.size()>=sizeof(buf)-2) throw runtime_error("long FASTA header");
            h.resize(h.find_last_not_of("\r\n")+1);
            pos=good=x=y=0;
            ++seq;
            continue;
        }
        for(unsigned char *p=(unsigned char*)buf;*p;p++) {
            if(*p<=32) continue;
            if(++pos>=0x80000000U) throw runtime_error("sequence exceeds 31-bit coordinates");
            int v=lookup[*p];
            if(v<0){ good=0; x=y=0; continue; }
            x=((x<<2)|v)&((1ULL<<42)-1);
            y=(y>>2)|(uint64_t(3-v)<<40);
            if(++good<21) continue;
            uint64_t key=min(x,y);
            if((mix(key)&127)==0) hits.push_back({key,seq,(pos-20)|(uint32_t(x>y)<<31)});
        }
    }
    if(!seq || !gzeof(fp) || gzclose(fp)!=Z_OK) return 4;
    record();
    sort(hits.begin(),hits.end(),[](auto&a,auto&b){return a.key<b.key;});
    uint64_t kept=0;
    for(size_t i=0,j;i<hits.size();i=j) {
        for(j=i+1;j<hits.size()&&hits[j].key==hits[i].key;++j) {}
        if(j==i+1){ out.write((char*)&hits[i],sizeof(Hit)); ++kept; }
    }
    out.close(); ids.close();
    cout<<prefix<<" sequences="<<seq<<" sampled="<<hits.size()<<" unique="<<kept<<'\n';
    if(!out||!ids||kept==0) return 5;
}
