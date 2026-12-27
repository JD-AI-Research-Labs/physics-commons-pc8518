// SPDX-License-Identifier: Apache-2.0
// Integer coefficients of h_A(1-t) at all non-vanishing supports.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;

static int u[24],v[24],parent[16];
using Row = int32_t[10];
struct Polynomial { Row coef; };
static Polynomial binomial[10];
static vector<Polynomial> table;

static int root(int i) {
    while(parent[i]!=i) i=parent[i];
    return i;
}

static void visit(int p,int mask,int d) {
    if(p==0) {
        if(d>9) throw invalid_argument("disconnected");
        table[mask]=binomial[d];
        return;
    }
    --p;
    visit(p,mask,d);
    int s=root(u[p]), t=root(v[p]);
    parent[s]=t;
    visit(p,mask | (1 << p),d+(s==t));
    parent[s]=s;
}

int main() {
    int n,m=0,e;
    if(!(cin>>n) || n<2 || n>16) throw invalid_argument("n");
    while(cin>>e){
        int x=e/16,y=e%16;
        if(m==24 || x<0 || x>=y || y>=n) throw invalid_argument("edge");
        u[m]=x;v[m++]=y;
    }
    if(!cin.eof() || m-n+1!=9) throw invalid_argument("corank");
    binomial[0].coef[0]=1;
    for(int i=1;i<=9;++i) {
        binomial[i]=binomial[i-1];
        for(int j=1;j<=i;++j) binomial[i].coef[j]-=binomial[i-1].coef[j-1];
    }
    for(int i=0;i<n;++i) parent[i]=i;
    int count=1<<m;
    table.resize(count);
    visit(m,0,0);
    for(int step=1;step<count;step*=2)
        for(int j=0;j<count;j+=2*step)
            for(int i=j;i<j+step;++i)
                for(int d=0;d<=9;++d)
                    table[i+step].coef[d]-=table[i].coef[d];
    for(int mask=0;mask<count;++mask) {
        int d=9;
        auto& row=table[mask].coef;
        while(d>=0 && row[d]==0) --d;
        if(d<0) continue;
        cout << mask;
        for(int i=0;i<=d;++i) cout << ' ' << row[i];
        cout << '\n';
    }
    if(!cout.flush()) throw runtime_error("cannot write supports");
}
