// SPDX-License-Identifier: Apache-2.0
// Test a polynomial norm upper bound and send unresolved cases to stdout.
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
using namespace std;
using U = uint64_t;
using Wide = __uint128_t;
constexpr U unit = U(1) << 36;
constexpr U cap = U(1) << 54;
#ifdef CORANK_NINE
constexpr int a=1, b=4, k=9;
#else
constexpr int a=27, b=100, k=8;
#endif
static U power_r[49];

static U upper(U x, U y) {
    // All bounds have denominator unit. Ceiling, rejecting any overflow.
    Wide v=(Wide(x)*y+unit-1)/unit;
    if(v>=cap) throw overflow_error("bound too large");
    return static_cast<U>(v);
}

struct Edge { int u,v,len; };
struct Graph {
    int m=0;
    Edge e[24];
    void remove(int i){e[i]=e[--m];}
    int other(int i, int v) const {return e[i].u+e[i].v-v;}
};

static U bound(Graph g) {
    for(;;) {
        if(!g.m) return 0;
        int deg[16]={};
        for(int i=0;i<g.m;++i) {
            Edge z=g.e[i];
            if(z.u==z.v){
                U x=power_r[z.len-1];
                g.remove(i);
                return x+upper(unit+x,bound(g));
            }
            ++deg[z.u]; ++deg[z.v];
        }
        int v=0;
        while(v<16 && (deg[v]==0 || deg[v]>2)) ++v;
        if(v==16) {
            int best=-1, pos=-1;
            for(int i=0;i<g.m;++i) {
                Edge z=g.e[i];
                int score=64*z.len-deg[z.u]-deg[z.v];
                if(score>best) {pos=i; best=score;}
            }
            Edge z=g.e[pos];
            g.remove(pos);
            U left=bound(g);
            for(int i=0;i<g.m;++i) {
                if(g.e[i].u==z.v) g.e[i].u=z.u;
                if(g.e[i].v==z.v) g.e[i].v=z.u;
            }
            U right=bound(g);
            return left+upper(power_r[z.len],left+right);
        }
        int first=-1;
        for(int i=0;i<g.m;++i) if(g.e[i].u==v || g.e[i].v==v){
            if(deg[v]==1){g.remove(i); break;}
            if(first<0){first=i;continue;}
            g.e[first]={g.other(first,v),g.other(i,v),g.e[first].len+g.e[i].len};
            g.remove(i);
            break;
        }
    }
}

int main() {
    power_r[0]=unit;
    for(int i=1;i<=48;++i) power_r[i]=(a*power_r[i-1]+b-1)/b;
    string s;
    int total=0, deferred=0;
    while(getline(cin,s)) {
        istringstream row(s);
        int n,e;
        if(!(row>>n) || n<2 || n>2*k-2) throw invalid_argument("n");
        Graph g{};
        while(row>>e) {
            int x=e/16,y=e%16;
            if(g.m==3*k-3||x<0||x>=y||y>=n) throw invalid_argument("edge");
            g.e[g.m++]={x,y,1};
        }
        if(!row.eof() || g.m-n+1!=k) throw invalid_argument("corank");
        for(int i=0;i<g.m;++i) for(int j=0;j<i;++j)
            if(g.e[i].u==g.e[j].u && g.e[i].v==g.e[j].v)
                g.e[i].len=g.e[j].len=2;
        ++total;
        if(bound(g)>=unit){cout << s << '\n';++deferred;}
    }
    if(!cin.eof() || !cout.flush()) throw runtime_error("I/O");
    cerr << "kernels " << total << " deferred " << deferred << endl;
}
