// Intersect nine sorted, whole-assembly unique-marker indexes in one pass.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
struct Hit { uint64_t key; uint32_t seq, pos; };
struct Row { uint64_t key; array<uint32_t,9> seq,pos; };
static_assert(sizeof(Row)==80 && sizeof(Hit)==16);
int main(int argc,char**argv) {
    if(argc!=10) return 2;
    ifstream in[9];
    Hit h[9];
    for(int i=0;i<9;i++){
        in[i].open(argv[i+1],ios::binary);
        if(!in[i].read((char*)&h[i],sizeof(Hit))) return 3;
    }
    vector<Row> rows;
    rows.reserve(6000000);
    uint64_t goal=h[0].key;
    while(true){
        bool equal=true;
        for(int i=0;i<9;i++){
            while(h[i].key<goal) {
                if(!in[i].read((char*)&h[i],sizeof(Hit))) {
                    if(in[i].bad() || in[i].gcount()!=0) return 4;
                    goto done;
                }
            }
            if(h[i].key>goal){goal=h[i].key;equal=false;}
        }
        if(!equal) continue;
        Row r;
        r.key=goal;
        for(int i=0;i<9;i++){
            r.seq[i]=h[i].seq;
            r.pos[i]=h[i].pos^(h[0].pos&0x80000000U);
        }
        rows.push_back(r);
        if(!in[0].read((char*)&h[0],sizeof(Hit))){
            if(in[0].bad() || in[0].gcount()!=0) return 5;
            break;
        }
        goal=h[0].key;
    }
done:
    cerr<<"Unique nine-way 21-mers: "<<rows.size()<<'\n';
    if(rows.empty()) return 6;
    sort(rows.begin(),rows.end(),[](auto&a,auto&b){
        if(a.seq[0]!=b.seq[0]) return a.seq[0]<b.seq[0];
        return a.pos[0]<b.pos[0];
    });
    ofstream f("shared.bin",ios::binary);
    f.write((char*)rows.data(),sizeof(Row)*rows.size());
    f.close();
    return !f;
}
