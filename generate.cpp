// SPDX-License-Identifier: Apache-2.0
// Output one kernel per line, endpoints encoded as u*16+v (u<v).
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Edges = vector<int>;
using Labels = array<int,16>;

static Edges label(int n, const Edges& edges, Labels cell, int count) {
    array<pair<uint64_t,int>,16> order;
    while(count < n) {
        uint64_t key[16] = {};
        for(int e : edges) {
            key[e/16] += uint64_t(1) << (4*cell[e%16]);
            key[e%16] += uint64_t(1) << (4*cell[e/16]);
        }
        for(int i=0;i<n;++i) order[i]={key[i],i};
        sort(order.begin(), order.begin()+n, [&](auto a,auto b){
            if(cell[a.second]!=cell[b.second]) return cell[a.second]<cell[b.second];
            return a.first<b.first;
        });
        Labels refined{};
        int next=0;
        for(int i=0;i<n;++i) {
            int v=order[i].second;
            if(i==0 || cell[v]!=cell[order[i-1].second] || order[i].first!=order[i-1].first)
                ++next;
            refined[v]=next-1;
        }
        if(next==count) break;
        count=next;
        cell=refined;
    }
    if(count==n) {
        Edges out;
        out.reserve(edges.size());
        for(int e : edges) {
            int x=cell[e/16], y=cell[e%16];
            out.push_back(16*min(x,y)+max(x,y));
        }
        sort(out.begin(),out.end());
        return out;
    }
    int size[16]={};
    for(int i=0;i<n;++i) ++size[cell[i]];
    int pick=-1;
    for(int i=0;i<count;++i)
        if(size[i]>1 && (pick<0 || size[i]<size[pick])) pick=i;
    Edges best;
    for(int i=0;i<n;++i) if(cell[i]==pick) {
        Labels finer=cell;
        finer[i]=count;
        Edges trial=label(n,edges,finer,count+1);
        if(best.empty() || trial<best) best=std::move(trial);
    }
    return best;
}

static void generate(int last) {
    set<Edges> parents{{1,1,1}};
    for(int k=2;k<last;++k) {
        set<Edges> next;
        for(const auto& edges : parents) {
            int n=int(edges.size())+1-k, sites=n+int(edges.size());
            for(int i=0;i<sites;++i) for(int j=i+(i<n);j<sites;++j) {
                Edges a=edges;
                int m=n;
                auto choose=[&](int p){
                    if(p<n) return p;
                    int e=a[p-n],v=m++;
                    a[p-n]=16*(e/16)+v;
                    a.push_back(16*(e%16)+v);
                    return v;
                };
                int x=choose(i);
                int y=choose(j);
                a.push_back(16*x+y);
                next.insert(label(m,a,Labels{},1));
            }
        }
        parents.swap(next);
        cerr << "corank " << k+1 << " kernels " << parents.size() << endl;
    }
    for(const auto& edges : parents) {
        cout << edges.size()+1-last;
        for(int e : edges) cout << ' ' << e;
        cout << '\n';
    }
    if(!cout.flush()) throw runtime_error("cannot write kernels");
}

int main(int argc, char** argv) {
    int k=argc==2 ? stoi(argv[1]) : 8;
    if(k<2 || k>9) throw invalid_argument("choose a corank from 2 through 9");
    generate(k);
}
