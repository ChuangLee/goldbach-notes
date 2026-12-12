// Group positions by their entire M07 word. Each additional packed lane
// refines the previous partition. Only a few lanes must coexist in memory.
#define M09_TAPE_LIBRARY
#include "../M09/tape.cpp"

struct Pair {
    uint32_t parent;
    Word bits;
    uint32_t id;
};

struct Index {
    vector<Pair> slot;
    vector<Delta> states;
    const vector<Delta> &old;
    const array<Word,64> &ids;
    Index(const vector<Delta> &prev, const array<Word,64> &labels)
        : slot(1024),old(prev),ids(labels) {}
    size_t home(uint32_t parent, Word bits) const {
        Word x=bits+0x9e3779b97f4a7c15ULL*parent;
        x^=x>>32;
        x*=0xd6e8feb86659fd93ULL;
        return (x^(x>>32)) & (slot.size()-1);
    }
    void grow() {
        vector<Pair> tmp(slot.size()*2);
        slot.swap(tmp);
        for (const auto &p:tmp) if (p.id) {
            size_t i=home(p.parent,p.bits);
            while (slot[i].id) i=(i+1)&(slot.size()-1);
            slot[i]=p;
        }
    }
    uint32_t intern(uint32_t parent, Word bits) {
        size_t i=home(parent,bits);
        while (slot[i].id) {
            auto &v=slot[i];
            if (parent==v.parent && bits==v.bits) return v.id-1;
            i=(i+1)&(slot.size()-1);
        }
        auto idx=uint32_t(states.size());
        slot[i]={parent,bits,idx+1};
        auto &d=states.emplace_back(old[parent]);
        while (bits) {
            int key=ids[__builtin_ctzll(bits)];
            d[key/64]|=Word(1)<<(key%64);
            bits&=bits-1;
        }
        if (states.size()*2>slot.size()) grow();
        return idx;
    }
};

struct Counts {
    uint32_t count[16]{}, first[16]{};
};

int main(int argc, char **argv) {
    if (argc!=4) return 1;
    int n=atoi(argv[1]), workers=atoi(argv[2]), mode=atoi(argv[3]);
    if (workers<1 || n<3 || !(n&1) || n>=(1<<28)) return 1;
    auto dec=make_unique<Decoder>();
    dec->read();
    auto raw=colors(n,mode);
    vector<uint32_t> id(n/2);
    vector<Delta> states(1);
    int count=int(dec->jobs.size());
    for (int b=0;b<count;b+=workers) {
        int width=min(count-b,workers);
        parallel(width,width,[&](int i,int) {
            dec->jobs[b+i].fold(raw,mode&1);
        });
        for (int i=b;i<b+width;++i) {
            Index next(states,dec->labels[i]);
            auto &lane=dec->jobs[i].state;
            for (size_t k=0;k<id.size();++k) id[k]=next.intern(id[k],lane[k]);
            states.swap(next.states);
            vector<Word>().swap(lane);
        }
        fprintf(stderr,"lanes %d/%d, states %zu\n",b+width,count,states.size());
    }
    vector<Counts> hist(states.size());
    for (int k=0;k<n/2;++k) {
        int position=2*k+3;
        int j=max(0,31-__builtin_clz(unsigned(position))-12);
        auto &h=hist[id[k]];
        if (!h.count[j]++) h.first[j]=position;
    }
    for (size_t i=0;i<states.size();++i) {
        if (!fwrite(&states[i],sizeof(Delta),1,stdout) ||
            !fwrite(&hist[i],sizeof(Counts),1,stdout)) return 2;
    }
}
