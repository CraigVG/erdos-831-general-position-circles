// Enumerate ordered six- and seven-point words from necessary ordered five-point restrictions.
// With output mode "seven", all seven-vertex words are represented up to vertex permutations.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using Triple=std::array<int,3>;
std::vector<Triple> triples(int n,bool colex) {
    std::vector<Triple> ts;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++)ts.push_back({i,j,k});
    if(colex)std::sort(ts.begin(),ts.end(),[](Triple a,Triple b){
        std::reverse(a.begin(),a.end());std::reverse(b.begin(),b.end());return a<b;
    });
    return ts;
}
int idx(const std::vector<Triple>&ts,Triple t){
    std::sort(t.begin(),t.end());auto i=std::find(ts.begin(),ts.end(),t);assert(i!=ts.end());return i-ts.begin();
}
int n=7,cap=0,palette=5;
std::vector<char> allowed;
std::vector<std::vector<int>> subsets;
std::array<std::vector<int>,35> affected;
std::vector<int> state;
std::array<int,35> colours;
std::vector<std::vector<int>> perm6,perm7;
std::vector<Triple> ts;
long long reached6=0,canonical6=0,reached7=0,orbits7=0;
std::string seed;
std::vector<std::vector<int>> transforms(int size){
    auto tv=triples(size,true);std::vector<int> pm;for(int i=0;i<size;i++)pm.push_back(i);
    std::vector<std::vector<int>> out;
    do{std::vector<int> m;for(auto [i,j,k]:tv)m.push_back(idx(tv,{pm[i],pm[j],pm[k]}));out.push_back(m);}
    while(std::next_permutation(pm.begin(),pm.end()));return out;
}
bool minimal(const std::vector<std::vector<int>>& perms){
    for(auto&m:perms)for(int j=0;j<int(m.size());j++){
        if(colours[m[j]]<colours[j])return false;
        if(colours[m[j]]>colours[j])break;
    }
    return true;
}
void emit(int size){
    auto t=triples(size,true);
    for(auto x:triples(size,false))std::cout<<colours[idx(t,x)];
    std::cout<<"\n";
}
void dfs(int level){
    if(cap && orbits7>=cap)return;
    // Any smaller labelling of this prefix is also a smaller labelling of the full word.
    if(level==20){
        reached6++;if(!minimal(perm6))return;
        int mask=0;for(int i=0;i<20;i++)mask|=1<<colours[i];if(__builtin_popcount((unsigned)mask)<5)return;
        canonical6++;if(n==6){emit(6);return;}
    }
    if(level==35){
        reached7++;
        if(!minimal(perm7))return;
        for(int v=0;v<7;v++){
            int m=0;
            for(int i=0;i<35;i++)if(std::find(ts[i].begin(),ts[i].end(),v)==ts[i].end())m|=1<<colours[i];
            if(__builtin_popcount((unsigned)m)<5)return;
        }
        orbits7++;emit(7);return;
    }
    int from=level<10?seed[level]-'0':0,end=level<10?from+1:palette;
    const auto& list=affected[level];
    int before[6];for(size_t k=0;k<list.size();k++)before[k]=state[list[k]];
    for(int c=from;c<end;c++){
        // Recompute every affected prefix from before, including after a rejected sibling.
        bool ok=true;
        for(size_t k=0;k<list.size();k++){
            const int value=palette*before[k]+c;state[list[k]]=value;
            if(!allowed[value]){ok=false;break;}
        }
        if(ok){colours[level]=c;dfs(level+1);}
    }
    for(size_t k=0;k<list.size();k++)state[list[k]]=before[k];
}
int main(int argc,char**argv){
    if(argc<3)return 2;n=std::stoi(argv[1]);assert(n==6||n==7);if(argc>3)cap=std::stoi(argv[3]);if(argc>4)palette=std::stoi(argv[4]);
    size_t states=2;for(int i=0;i<10;i++)states*=palette;allowed.resize(states);
    ts=triples(n,true);perm6=transforms(6);if(n==7)perm7=transforms(7);
    auto lx=triples(5,false),co=triples(5,true);std::vector<std::vector<int>> pm;
    for(auto& tr:transforms(5)){std::vector<int> m;for(auto j:tr)m.push_back(idx(lx,co[j]));pm.push_back(m);}
    std::ifstream f(argv[2]);if(!f)return 2;std::string w;std::set<std::string> seeds;
    while(f>>w){
        assert(w.size()==10);std::string least="9";
        for(auto& t:pm){
            int state=1;std::string s;
            for(int j:t){const char c=w[j];s+=c;state=palette*state+c-'0';allowed[state]=1;}
            least=std::min(least,s);
        }
        seeds.insert(least);
    }
    for(int m=0;m<(1<<n);m++)if(__builtin_popcount((unsigned)m)==5){
        int id=state.size();state.push_back(1);
        for(int j=0;j<int(ts.size());j++){
            auto [a,b,c]=ts[j];int v=(1<<a)|(1<<b)|(1<<c);
            if((m&v)==v)affected[j].push_back(id);
        }
    }
    const int stride=argc>5?std::stoi(argv[5]):1, residue=argc>6?std::stoi(argv[6]):0;
    int serial=0;
    for(auto& s:seeds){if(serial++%stride!=residue)continue;seed=s;dfs(0);if(cap&&orbits7>=cap)break;}
    std::cerr<<"seed_orbits "<<seeds.size()<<" rooted_six "<<reached6<<" canonical_six "<<canonical6
             <<" reached_seven "<<reached7<<" canonical_seven "<<orbits7<<" cap "<<cap<<"\n";
}
