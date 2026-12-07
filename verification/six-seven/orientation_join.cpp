// Join the orientation choices of five-point restrictions on a seven-point word.
// Bit 1 means the corresponding sorted ordinary or lifted determinant is positive.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>
using Wide=__uint128_t;
using Small=uint16_t;
std::vector<int> comb(int n,int k) {
 std::vector<int> v(k);for(int i=0;i<k;i++)v[i]=i;std::vector<int> out;
 while(true){
   int m=0;for(auto i:v)m|=1<<i;out.push_back(m);
   int j=k-1;while(j>=0 && v[j]==n-k+j)j--;if(j<0)break;
   ++v[j];for(int i=j+1;i<k;i++)v[i]=v[i-1]+1;
 }
 return out;
}
int idx(const std::vector<int>& v,int n){auto i=std::find(v.begin(),v.end(),n);assert(i!=v.end());return i-v.begin();}
struct Ref{uint32_t offset;int count;};
struct Geometry{
 std::array<int,10> triples;Wide fields=0;std::vector<Wide> spread;
};
std::vector<Geometry> five;
std::unordered_map<uint32_t,Ref> possible;
std::vector<Small> all_masks;
void prepare(const char* path){
 const auto triple5=comb(5,3),quad5=comb(5,4),triple7=comb(7,3),quad7=comb(7,4);
 auto local=triple5;local.insert(local.end(),quad5.begin(),quad5.end());
 for(int set:comb(7,5)){
   std::array<int,5> v;int j=0;for(int i=0;i<7;i++)if(set&(1<<i))v[j++]=i;
   Geometry f;std::array<int,15> bits;
   for(int i=0;i<15;i++){
     int g=0;for(int q=0;q<5;q++)if(local[i]&(1<<q))g|=1<<v[q];
     if(i<10)f.triples[i]=bits[i]=idx(triple7,g);else bits[i]=35+idx(quad7,g);
     f.fields|=Wide(1)<<bits[i];
   }
   f.spread.resize(1<<15);for(int m=1;m<(1<<15);m++)
      f.spread[m]=f.spread[m&(m-1)]|(Wide(1)<<bits[__builtin_ctz((unsigned)m)]);
   five.push_back(std::move(f));
 }
 struct Map{std::array<int,10> tri;std::vector<Small> sign;};
 std::vector<Map> maps;
 std::array<int,5> pm={0,1,2,3,4};
 do{
   Map m;std::array<int,15> target;int flip=0;
   for(int i=0;i<15;i++){
     int dst=0,parity=0;
     for(int a=0;a<5;a++)if(local[i]&(1<<a)){
       dst|=1<<pm[a];for(int b=a+1;b<5;b++)if((local[i]&(1<<b))&&pm[b]<pm[a])parity^=1;
     }
     int old=i<10?idx(triple5,dst):10+idx(quad5,dst);
     if(i<10)m.tri[i]=old;
     target[old]=i;flip|=parity<<i;
   }
   m.sign.resize(1<<15);m.sign[0]=flip;
   for(int i=1;i<(1<<15);i++)m.sign[i]=m.sign[i&(i-1)]^(1<<target[__builtin_ctz((unsigned)i)]);
   maps.push_back(std::move(m));
 }while(std::next_permutation(pm.begin(),pm.end()));
 std::ifstream rows(path);assert(rows);std::string line,w;
 while(std::getline(rows,line)){
   std::istringstream parse(line);int count;parse>>w>>count;assert(w.size()==10);
   std::vector<int> masks;int s;while(parse>>s)masks.push_back(s);
   assert(count<0||count==int(masks.size()));
   for(const auto& m:maps){
     uint32_t key=0;for(int j:m.tri)key=8*key+w[j]-'0';
     auto p=possible.find(key);
     // Each complete representation is a necessary test. One suffices.
     if(p!=possible.end()&&(p->second.count>=0||count<0))continue;
     Ref r{uint32_t(all_masks.size()),count<0?-1:2*count};
     for(int s:masks)if(count>=0){Small t=m.sign[s];all_masks.push_back(t);all_masks.push_back(t^0x7fff);}
     possible[key]=r;
   }
 }
}
struct Check{
 std::array<Ref,21> refs{};
 std::set<std::pair<Wide,Wide>> solutions;
 bool enumerate=false;
 bool extend(Wide used,Wide value,uint32_t todo){
   if(!todo){solutions.emplace(used,value);return !enumerate || solutions.size()>32;}
   int best=-1,nmin=100000;
   for(uint32_t mask=todo;mask;mask&=mask-1){
     int i=__builtin_ctz(mask);assert(i<21);const auto& g=five[i];auto r=refs[i];
     Wide common=used&g.fields;
     if(!common && r.count>=nmin)continue;
     int count=0;for(int j=0;j<r.count;j++){
       if(!((g.spread[all_masks[r.offset+j]]^value)&common) && ++count>=nmin)break;
     }
     if(!count)return false;
     if(count<nmin){nmin=count;best=i;}
   }
   assert(best>=0);const auto& g=five[best];auto r=refs[best];Wide common=used&g.fields;
   for(int j=0;j<r.count;j++){
     Wide lab=g.spread[all_masks[r.offset+j]];
     if(!((lab^value)&common) && extend(used|g.fields,value|lab,todo^(1u<<best)))return true;
   }
   return false;
 }
 bool apply(const std::string& w) {
   uint32_t todo=0;
   for(int i=0;i<21;i++){
     int mask=0;for(int j:five[i].triples)mask|=1<<(w[j]-'0');
     uint32_t key=0;
     for(int j:five[i].triples){int v=w[j]-'0';key=8*key+__builtin_popcount((unsigned)(mask&((1<<v)-1)));}
     auto it=possible.find(key);
     if(it==possible.end())continue; // An unaudited local word supplies no restriction.
     refs[i]=it->second;if(refs[i].count==0)return false;if(refs[i].count>0)todo|=1u<<i;
   }
   solutions.clear();extend(1,1,todo);return !solutions.empty();
 }
};
int main(int argc,char**argv){
 if(argc<3)return 2;prepare(argv[1]);
 #pragma omp parallel for schedule(dynamic)
 for(int i=2;i<argc;i++){
   std::ifstream input(argv[i]);assert(input);std::ofstream out(std::string(argv[i])+".orient");std::ofstream labs;Check c;
   c.enumerate=(std::getenv("LANEC_MASKS")!=nullptr);if(c.enumerate)labs.open(std::string(argv[i])+".masks");std::string w;long long total=0,kept=0;
   while(input>>w){assert(w.size()==35);total++;if(c.apply(w)){out<<w<<"\n";kept++;
     if(c.enumerate){labs<<w; if(c.solutions.size()>32)labs<<" *";
       else for(auto [u,v]:c.solutions)labs<<" "<<std::hex<<(uint64_t)(u>>64)<<","<<(uint64_t)u<<","<<(uint64_t)(v>>64)<<","<<(uint64_t)v<<std::dec;labs<<"\n";}
   }}
   #pragma omp critical
   {std::cerr<<argv[i]<<" "<<total<<" "<<kept<<"\n";}
 }
}
