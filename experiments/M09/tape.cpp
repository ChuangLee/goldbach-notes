// M08 residuals. Fold 64 programs sharing a graph in one word.
// Input: (e,j,transform,mask,address,basis-index,25 hex digits) for each program.
#include "sieve.hpp"
#include <array>
#include <cassert>
#include <iostream>
#include <memory>
#include <string>
using Word=uint64_t;
using Delta=array<Word,32>;
struct Token {
    int e,j,op,mask,id,free;
    string code;
};
struct Batch {
    int e,j;
    Word keep[16]{}, flip[16]{}, init[16]{};
    vector<Word> state;
    Batch(int e,int j):e(e),j(j){}
    void fold(const vector<uint8_t>& raw, bool rev) {
        int n=int(raw.size())-1;
        state.resize(n/2);
        for (int i=0;i<n/2;++i) state[i]=init[raw[2*i+3]];
        for (int k=3;k<=n;k+=2) {
            int p=rev?n+3-k:k;
            Word a=keep[raw[p]], b=flip[raw[p]];
            auto hit=[&](int dst) {
                auto &x=state[(dst-3)/2];
                x=(x&a)^b;
            };
            for (int64_t q=p;q<=n;) {
                if (q!=p) hit(q);
                if (e) for (int d=3;;d+=2) {
                    int64_t v=q;
                    for (int t=0;t<e && v<=n;++t) v*=d;
                    if (v>n) break;
                    hit(v);
                }
                if (!j) break;
                for (int t=0;t<j && q<=n;++t) q*=p;
            }
        }
    }
};

struct Source { int lane,bit; };
struct Decoder {
    vector<Batch> jobs;
    array<Source,100> free;
    Delta unit[100]{}, lut[13][256]{};
    vector<array<Word,64>> labels;
    void read() {
        Token t;
        int bit=64;
        while (cin>>t.e>>t.j>>t.op>>t.mask>>t.id>>t.free>>t.code) {
            if (bit==64 || jobs.back().e!=t.e || jobs.back().j!=t.j) {
                bit=0;
                jobs.emplace_back(t.e,t.j);
                labels.push_back({});
            }
            int lane=jobs.size()-1;
            auto &g=jobs.back();
            Word u=Word(1)<<bit;
            for (int x=0;x<16;++x) {
                int y=__builtin_parity(x&t.mask);
                if (y) g.init[x]|=u;
                if (t.op>>y&1) g.flip[x]|=u;
                if ((t.op^(t.op>>2))>>y&1) g.keep[x]|=u;
            }
            if (t.free>=0) free[t.free]={lane,bit};
            labels[lane][bit]=t.id;
            for (int j=0; j<25; ++j) {
                int nibble=stoi(t.code.substr(24-j,1),nullptr,16);
                for (int i=0;i<4;++i) if ((nibble>>i)&1)
                    unit[4*j+i][t.id/64]|=Word(1)<<(t.id%64);
            }
            ++bit;
        }
        for (int j=0;j<13;++j) for (int m=1;m<256;++m) {
            int i=8*j+__builtin_ctz(m);
            if (i<100) for (int k=0;k<32;++k)
                lut[j][m][k]=lut[j][m&(m-1)][k]^unit[i][k];
        }
    }
    Delta decode(int i) const {
        Delta x{};
        for (int k=0;k<13;++k) {
            int m=0;
            for (int j=8*k;j<min(8*k+8,100);++j) {
                auto q=free[j];
                m|=((jobs[q.lane].state[i]>>q.bit)&1)<<(j%8);
            }
            for (int r=0;r<32;++r) x[r]^=lut[k][m][r];
        }
        for (size_t l=0;l<jobs.size();++l) {
            Word w=jobs[l].state[i];
            while (w) {
                int id=labels[l][__builtin_ctzll(w)];
                x[id/64]^=Word(1)<<(id%64);
                w&=w-1;
            }
        }
        return x;
    }
};

static vector<uint8_t> colors(int n, unsigned mode) {
    assert(n%2==1 && n<(1<<28));
    vector<uint8_t> raw(n+1);
    for (int k=0;k<4;++k) {
        int a=array<int,4>{-2,1,2,4}[k], r=array<int,4>{2,1,0,0}[k];
        for (int x=1; (a+r*r)*x*x<=n; ++x) {
            int u=a*x*x;
            for (int y=r*x+1; y*y+u<=n; ++y) if ((y*y+u)%2)
                raw[y*y+u]^=1<<k;
        }
    }
    if (mode>1) {
        // Re-sample observed labels. No true bits beyond 524287.
        vector<int> vocab;
        for (int j=0;j<16;++j)
            if (find(raw.begin(),raw.end(),j)!=raw.end()) vocab.push_back(j);
        uint32_t seed=mode>>1;
        for (auto &x:raw) {
            seed^=seed<<13; seed^=seed>>17; seed^=seed<<5;
            x=vocab[seed%vocab.size()];
        }
    }
    return raw;
}

#ifndef M09_TAPE_LIBRARY
int main(int argc,char **argv) {
    if (argc!=4) return 1;
    int n=atoi(argv[1]), workers=atoi(argv[2]);
    unsigned mode=atoi(argv[3]);
    bool rev=mode&1;
    auto machine=make_unique<Decoder>();
    machine->read();
    auto raw=colors(n,mode);
    parallel(machine->jobs.size(),workers,[&](int i,int) {
        machine->jobs[i].fold(raw,rev);
    });
    int size=4096;
    struct Record { Word position; Delta delta; };
    vector<vector<Record>> out((n/2+size-1)/size);
    parallel(out.size(),workers,[&](int block,int) {
        for (int i=size*block;i<min(n/2,size*(block+1));++i) {
            auto d=machine->decode(i);
            if (d!=Delta{}) out[block].push_back({Word(2*i+3),d});
        }
    });
    for (auto &v:out) if (!v.empty())
        if (fwrite(v.data(),sizeof(Record),v.size(),stdout)!=v.size()) return 2;
}
#endif
