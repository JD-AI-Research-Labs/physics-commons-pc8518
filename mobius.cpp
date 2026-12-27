// SPDX-License-Identifier: Apache-2.0
// Integer norm via a subset transform. Send unresolved cases to stdout.
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

using I = int64_t;
using Wide = __uint128_t;
constexpr I unit=I(1)<<58;
constexpr I a=7,b=26;
static I weights[49], values[9];
static int u[24],v[24],len[24],parent[16];
static vector<I> table;
static int root(int i) {
    while(parent[i]!=i) i=parent[i];
    return i;
}

// Write a^8 (1-b/a)^nullity to every cell, undoing each union on return.
static void visit(int p,int mask,int nullity) {
    if(p==0) {
        if (nullity>8) throw invalid_argument("disconnected");
        table[mask]=values[nullity];
        return;
    }
    --p;
    visit(p,mask,nullity);
    int s=root(u[p]), t=root(v[p]);
    parent[s]=t;
    visit(p,mask | (1 << p),nullity+(s==t));
    parent[s]=s;
}

static bool test(int n,int m) {
    for(int i=0;i<n;++i) parent[i]=i;
    int count=1<<m;
    table.resize(count);
    visit(m,0,0);
    for(int step=1;step<count;step*=2)
        for(int j=0;j<count;j+=2*step)
            for(int i=j;i<j+step;++i) table[i+step]-=table[i];
    if(table[0]!=values[0]) throw logic_error("normalization");
    Wide limit=Wide(values[0])*unit,total=0;
    for(int mask=1;mask<count;++mask) if(table[mask]) {
        int length=0;
        for(int z=mask;z;z&=z-1) length+=len[__builtin_ctz(unsigned(z))];
        total+=Wide(abs(table[mask]))*weights[length];
        if(total>=limit) return false;
    }
    return true;
}

int main() {
    weights[0]=unit;
    for(int i=1;i<=48;++i) weights[i]=(weights[i-1]*a+b-1)/b;
    for(int i=0;i<=8;++i) {
        values[i]=1;
        for(int j=0;j<8;++j) values[i]*=j<i ? a-b : a;
    }
    string line;
    int total=0, deferred=0;
    while(getline(cin,line)){
        istringstream row(line);
        int n,e,m=0;
        if(!(row>>n) || n<2 || n>14) throw invalid_argument("n");
        while(row>>e) {
            int x=e/16,y=e%16;
            if(m==21 || x<0 || x>=y || y>=n) throw invalid_argument("edge");
            u[m]=x;v[m]=y;len[m]=1;
            for(int j=0;j<m;++j) if(x==u[j] && y==v[j]) len[j]=len[m]=2;
            ++m;
        }
        if(!row.eof() || m-n+1!=8) throw invalid_argument("corank");
        ++total;
        if(!test(n,m)) {cout << line << '\n';++deferred;}
        if(total%5000==0) cerr << total << " done, " << deferred << " deferred" << endl;
    }
    if(!cin.eof() || !cout.flush()) throw runtime_error("I/O");
    cerr << "kernels " << total << " deferred " << deferred << endl;
}
