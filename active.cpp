// SPDX-License-Identifier: Apache-2.0
// Upper bounds for total nonempty support mass and all edge marginals.
#include <cstdint>
#include <algorithm>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
using namespace std;
using U=uint64_t;
constexpr U unit=U(1)<<42;
constexpr U cap=U(1)<<56;

struct Edge { int u,v,l; };
struct Graph {
    int m=0;
    Edge e[24];
    void remove(int i){e[i]=e[--m];}
    int other(int i, int v) const {return e[i].u+e[i].v-v;}
};
struct Result {
    U mass, edge[24];
};

static U scale(U x,int l) {
    if(!x) return 0;
    return l>=32 ? 1 : 1+((x-1)>>(2*l));
}

static Result bound(Graph g) {
    if(!g.m) return {};
    int deg[16]={};
    for(int i=0;i<g.m;++i){
        auto z=g.e[i];
        if(z.u==z.v){
            g.remove(i);
            Result out=bound(g);
            for(int j=0;j<g.m;j++) out.edge[j]+=scale(out.edge[j],z.l-1);
            out.edge[g.m]=out.edge[i];
            out.edge[i]=scale(unit+out.mass,z.l-1);
            out.mass+=out.edge[i];
            if(out.mass>=cap) throw overflow_error("bound too large");
            return out;
        }
        ++deg[z.u]; ++deg[z.v];
    }
    for(int v=0;v<16;++v)if(deg[v] && deg[v]<=2){
        int first=-1;
        for(int i=0;i<g.m;++i) if(g.e[i].u==v || g.e[i].v==v){
            if(deg[v]==1){
                g.remove(i);
                Result out=bound(g);
                out.edge[g.m]=out.edge[i]; out.edge[i]=0;
                return out;
            }
            if(first<0){first=i;continue;}
            g.e[first]={g.other(first,v),g.other(i,v),g.e[first].l+g.e[i].l};
            g.remove(i);
            Result out=bound(g);
            out.edge[g.m]=out.edge[i]; out.edge[i]=out.edge[first];
            return out;
        }
    }
    int best=-1,pos=-1;
    for(int i=0;i<g.m;++i){
        Edge z=g.e[i];
        int score=64*z.l-deg[z.u]-deg[z.v];
        if(score>best){pos=i;best=score;}
    }
    auto z=g.e[pos];
    g.remove(pos);
    Result left=bound(g);
    Graph h=g;
    for(int i=0;i<h.m;i++){
        if(h.e[i].u==z.v) h.e[i].u=z.u;
        if(h.e[i].v==z.v) h.e[i].v=z.u;
    }
    Result right=bound(h);
    U dx=0,dy=0,cx=0,cy=0;
    for(int i=0;i<g.m;++i){
        auto e=g.e[i];
        if(e.u==z.u||e.v==z.u){dx+=left.edge[i];cx+=right.edge[i];}
        if(e.u==z.v||e.v==z.v){dy+=left.edge[i];cy+=right.edge[i];}
    }
    U a=min(left.mass,(min(dx,dy)+1)/2);
    U b=min(right.mass,min(cx,cy));
    for(int i=0;i<g.m;++i)
        left.edge[i]+=scale(min(left.edge[i],a)+min(right.edge[i],b),z.l);
    left.edge[g.m]=left.edge[pos];
    left.edge[pos]=scale(a+b,z.l);
    left.mass+=left.edge[pos];
    if(left.mass>=cap) throw overflow_error("bound too large");
    return left;
}
int main() {
    string s;
    int total=0, deferred=0;
    while(getline(cin,s)) {
        istringstream row(s);
        int n,e;
        if(!(row>>n) || n<2 || n>16) throw invalid_argument("n");
        Graph g{};
        while(row>>e) {
            int x=e/16,y=e%16;
            if(g.m==24||x<0||x>=y||y>=n) throw invalid_argument("edge");
            g.e[g.m++]={x,y,1};
        }
        if(!row.eof() || g.m-n+1!=9) throw invalid_argument("corank");
        for(int i=0;i<g.m;++i) for(int j=0;j<i;++j)
            if(g.e[i].u==g.e[j].u && g.e[i].v==g.e[j].v)
                g.e[i].l=g.e[j].l=2;
        ++total;
        if(bound(g).mass>=unit){cout << s << '\n';++deferred;}
    }
    if(!cin.eof() || !cout.flush()) throw runtime_error("I/O");
    cerr << "kernels " << total << " deferred " << deferred << endl;
}
