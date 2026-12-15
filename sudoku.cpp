#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <thread>
#include <exception>
#include <atomic>
using U=__uint128_t;
using P=std::array<int,9>;
using T=std::array<int,3>;
using Clock=std::chrono::steady_clock;
std::string decimal(U x){std::string s;do{s+=char('0'+x%10);x/=10;}while(x);std::reverse(s.begin(),s.end());return s;}
uint64_t fact(int n){uint64_t x=1;for(int i=2;i<=n;++i)x*=i;return x;}
int first(U x){auto lo=uint64_t(x);return lo?std::countr_zero(lo):64+std::countr_zero(uint64_t(x>>64));}
struct Hash{size_t operator()(U x)const{return std::hash<uint64_t>{}(uint64_t(x))^(std::hash<uint64_t>{}(uint64_t(x>>64))*size_t(0x9e3779b9));}};
void require(bool b,const char* s){if(!b)throw std::runtime_error(s);}
std::vector<P> perms(int n){P p{};std::iota(p.begin(),p.end(),0);std::vector<P> a;do{a.push_back(p);}while(std::next_permutation(p.begin(),p.begin()+n));return a;}
std::vector<P> wreath(int b){auto ps=perms(b);std::vector<P> out;for(auto q:ps){auto rec=[&](auto&& self,int k,P p)->void{if(k==b){out.push_back(p);return;}for(auto r:ps){for(int i=0;i<b;++i)p[k*b+i]=q[k]*b+r[i];self(self,k+1,p);}};rec(rec,0,{});}return out;}
P compose(P p,P q,int n){P z{};for(int i=0;i<n;++i)z[i]=p[q[i]];return z;}
// Wreath conjugacy: for each block cycle record its length and internal product cycle type.
std::vector<int> wreath_key(P p,int b){int n=b*b;std::vector<int> keys;int seen=0;for(int j=0;j<b;++j)if(!(seen>>j&1)){int k=j,l=0;do{seen|=1<<k;k=p[k*b]/b;++l;}while(k!=j);P q{};for(int i=0;i<b;++i){int v=j*b+i;for(int s=0;s<l;++s)v=p[v];q[i]=v%b;}int mask=0;std::vector<int> lens;for(int i=0;i<b;++i)if(!(mask>>i&1)){int v=i,c=0;do{mask|=1<<v;v=q[v];++c;}while(v!=i);lens.push_back(c);}std::sort(lens.begin(),lens.end());int key=l;for(int x:lens)key=key*(n+1)+x;for(int i=lens.size();i<b;++i)key*=n+1;keys.push_back(key);}std::sort(keys.begin(),keys.end());return keys;}
struct Class{P p;uint64_t count=0;};
std::vector<Class> wreath_classes(const std::vector<P>& w,int b){std::map<std::vector<int>,Class> m;for(auto p:w){auto& c=m[wreath_key(p,b)];c.p=p;++c.count;}std::vector<Class> out;for(auto [k,c]:m)out.push_back(c);return out;}
std::vector<int> cell_perm(P p,P q,int n,bool tr){std::vector<int> a(n*n);for(int r=0;r<n;++r)for(int c=0;c<n;++c)a[r*n+c]=tr?p[c]*n+q[r]:p[r]*n+q[c];return a;}
std::vector<U> placements(int b){int n=b*b;std::vector<U> a;auto rec=[&](auto&& self,int r,int cols,int boxes,U mask)->void{if(r==n){a.push_back(mask);return;}for(int c=0;c<n;++c){int box=r/b*b+c/b;if(!(cols>>c&1)&&!(boxes>>box&1))self(self,r+1,cols|1<<c,boxes|1<<box,mask|(U(1)<<(r*n+c)));}};rec(rec,0,0,0,0);return a;}
U transform(U x,const std::vector<int>& g){U y=0;while(x){int i=first(x);x&=x-1;y|=U(1)<<g[i];}return y;}
struct Cover {
 struct Item{U mask;uint64_t multiplicity;};
 std::vector<Item> items;std::vector<std::vector<int>> by;std::unordered_map<U,uint64_t,Hash> memo;
 uint64_t count(U left){if(!left)return 1;auto it=memo.find(left);if(it!=memo.end())return it->second;int best=-1;size_t few=SIZE_MAX;U todo=left;while(todo){int c=first(todo);todo&=todo-1;size_t k=0;for(int i:by[c])if((items[i].mask&left)==items[i].mask){if(++k>=few)break;}if(!k)return 0;if(k<few){few=k;best=c;if(k==1)break;}}uint64_t ans=0;for(int i:by[best]){auto [m,w]=items[i];if((m&left)==m)ans+=w*count(left^m);}if(memo.size()<(size_t(1)<<20))memo.emplace(left,ans);return ans;}
};
uint64_t fixed_grids(const std::vector<U>& ps,const std::vector<int>& g,int n){
 // The union of a placement orbit must contain disjoint placements. Compress to cell-orbit bits.
 std::vector<int> orbit(n*n,-1);int nc=0;for(int i=0;i<n*n;++i)if(orbit[i]<0){int j=i;do{orbit[j]=nc;j=g[j];}while(j!=i);++nc;}
 std::unordered_map<U,int,Hash> idx;idx.reserve(ps.size());for(int i=0;i<int(ps.size());++i)idx.emplace(ps[i],i);
 std::vector<bool> seen(ps.size());std::unordered_map<U,uint64_t,Hash> weights;
 for(int i=0;i<int(ps.size());++i)if(!seen[i]){U x=ps[i],u=0;bool valid=true;do{int j=idx.at(x);seen[j]=true;if(u&x)valid=false;u|=x;x=transform(x,g);}while(x!=ps[i]);if(valid){U m=0;while(u){int c=first(u);u&=u-1;m|=U(1)<<orbit[c];}++weights[m];}}
 Cover cv;cv.by.resize(nc);for(auto [mask,w]:weights){U m=mask;int k=cv.items.size();cv.items.push_back({m,w});while(m){int c=first(m);m&=m-1;cv.by[c].push_back(k);}}
 // A commuting spatial symmetry preserving the pivot cell orbit permutes
 // its candidate placement orbits and bijects their complementary covers.
 U full=(U(1)<<nc)-1;
 int pivot=0;for(int c=1;c<nc;++c)if(cv.by[c].size()<cv.by[pivot].size())pivot=c;
 if(cv.by[pivot].empty())return 0;
 if(cv.by[pivot].size()<2)return cv.count(full);
 auto w=wreath(n==4?2:3);P id{};std::iota(id.begin(),id.end(),0);
 std::vector<std::vector<int>> actions;
 auto add=[&](const std::vector<int>& h){
  for(int i=0;i<n*n;++i)if(g[h[i]]!=h[g[i]])return;
  std::vector<int> a(nc);for(int i=0;i<n*n;++i)a[orbit[i]]=orbit[h[i]];
  if(a[pivot]==pivot)actions.push_back(std::move(a));
 };
 for(auto p:w){add(cell_perm(p,id,n,false));add(cell_perm(id,p,n,false));add(cell_perm(p,p,n,false));}
 std::unordered_map<U,int,Hash> lookup;
 for(int i:cv.by[pivot])lookup.emplace(cv.items[i].mask,i);
 std::vector<bool> visited(cv.items.size());uint64_t total=0;
 for(int i:cv.by[pivot])if(!visited[i]){
  std::vector<int> queue{i};visited[i]=true;uint64_t weight=0;
  for(size_t j=0;j<queue.size();++j){auto item=cv.items[queue[j]];weight+=item.multiplicity;
   for(auto& a:actions){int k=lookup.at(transform(item.mask,a));if(!visited[k]){visited[k]=true;queue.push_back(k);}}
  }
  total+=weight*cv.count(full^cv.items[i].mask);
 }
 return total;
}
U burnside(int b,U total,bool log){
 int n=b*b;auto w=wreath(b);auto cs=wreath_classes(w,b);auto ps=placements(b);auto id=perms(1).front();
 struct Job{std::vector<int> g;uint64_t mult;U fixed=0;};std::vector<Job> jobs;
 for(size_t i=0;i<cs.size();++i){
  for(size_t j=i;j<cs.size();++j)jobs.push_back({cell_perm(cs[i].p,cs[j].p,n,false),cs[i].count*cs[j].count*(i==j?1:2)});
  jobs.push_back({cell_perm(cs[i].p,id,n,true),cs[i].count*w.size()});
 }
 std::atomic<size_t> next{0};std::vector<std::thread> threads;
 unsigned workers=b==2?1:std::max(1u,std::min(4u,std::thread::hardware_concurrency()));
 for(unsigned k=0;k<workers;++k)threads.emplace_back([&]{for(;;){size_t i=next.fetch_add(1);if(i>=jobs.size())break;auto& j=jobs[i];bool ident=true;for(int c=0;c<n*n;++c)ident&=j.g[c]==c;j.fixed=ident&&b>2?total/fact(n):fixed_grids(ps,j.g,n);}});
 for(auto& t:threads)t.join();U sum=0;uint64_t group=0;
 for(auto& j:jobs){sum+=j.fixed*j.mult;group+=j.mult;if(log&&j.fixed)std::cerr<<"fixed contribution: "<<decimal(j.fixed)<<" x "<<j.mult<<'\n';}
 require(group==2*w.size()*w.size(),"group size");require(sum%group==0,"Burnside remainder");return sum/group;
}
struct Bands {
 static constexpr int all=(1<<9)-1;
 std::vector<T> parts;std::map<T,int> index;std::vector<P> normal;std::vector<int> canon,weight,normalized;std::vector<int> reps,frequency;std::vector<std::vector<std::pair<int,int>>> compatible;int d=0,base=0;
 int part(T a)const{std::sort(a.begin(),a.end());return index.at(a);}
 static int relabel(int m,const P& p){int z=0;while(m){int i=std::countr_zero(unsigned(m));m&=m-1;z|=1<<p[i];}return z;}
 int relabel_part(int a,const P& p)const{T t=parts[a];for(int& x:t)x=relabel(x,p);return part(t);}
 int key(int a,int b,int c)const{return normalized[a*d+b]*d+normalized[a*d+c];}
 int row_weight(int a,int b,int c)const{return weight[key(a,b,c)];}
 // Count proper edge colourings of digit/column incidence: first row is a perfect matching;
 // remaining graph is disjoint even cycles, with two orientations per component.
 int colourings(T a,T b,T c)const{std::array<int,9> col{};std::copy(a.begin(),a.end(),col.begin());std::copy(b.begin(),b.end(),col.begin()+3);std::copy(c.begin(),c.end(),col.begin()+6);int ans=0;auto rec=[&](auto&& self,int i,int used)->void{if(i==9){int remaining=all,cycles=0;while(remaining){int j=std::countr_zero(unsigned(remaining));int digits=col[j];int reached=0;do{int old=reached;for(int k=0;k<9;++k)if((col[k]&digits)&&!(reached>>k&1)){reached|=1<<k;digits|=col[k];}if(old==reached)break;}while(true);remaining&=~reached;++cycles;}ans+=1<<cycles;return;}int m=col[i]&~used;while(m){int bit=m&-m;m-=bit;col[i]^=bit;self(self,i+1,used|bit);col[i]^=bit;}};rec(rec,0,0);return ans;}
 Bands(){for(int a=1;a<=all;++a)if(std::popcount(unsigned(a))==3)for(int b=a+1;b<=all;++b)if(!(a&b)&&std::popcount(unsigned(b))==3){int c=all^a^b;if(c>b){index[{a,b,c}]=parts.size();parts.push_back({a,b,c});}}d=parts.size();base=part({7,7<<3,7<<6});normal.resize(d);for(int a=0;a<d;++a){int pos=0;for(int m:parts[a])while(m){int i=std::countr_zero(unsigned(m));m&=m-1;normal[a][i]=pos++;}}
 normalized.resize(d*d);for(int a=0;a<d;++a)for(int b=0;b<d;++b)normalized[a*d+b]=relabel_part(b,normal[a]);
 // Runtime action of the stabilizer of the first unordered partition, plus stack swaps.
 std::vector<P> gens;P id{};std::iota(id.begin(),id.end(),0);for(int i=0;i<9;++i)if(i%3!=2){auto p=id;std::swap(p[i],p[i+1]);gens.push_back(p);}for(int i=0;i<2;++i){auto p=id;for(int j=0;j<3;++j)std::swap(p[3*i+j],p[3*(i+1)+j]);gens.push_back(p);}
 std::vector<std::vector<int>> maps;for(auto p:gens){std::vector<int> m;for(int a=0;a<d;++a)m.push_back(relabel_part(a,p));maps.push_back(std::move(m));}
 canon.assign(d*d,-1);weight.resize(d*d);for(int v=0;v<d*d;++v)if(canon[v]<0){int a=v/d,b=v%d;int w=colourings(parts[base],parts[a],parts[b]);std::vector<int> queue{v};canon[v]=v;for(size_t i=0;i<queue.size();++i){int x=queue[i]/d,y=queue[i]%d;auto insert=[&](int k){if(canon[k]<0){canon[k]=v;queue.push_back(k);}};for(auto& m:maps)insert(m[x]*d+m[y]);insert(y*d+x);insert(key(x,base,y));}for(int k:queue)weight[k]=w;reps.push_back(v);frequency.push_back(queue.size());}
 // Ordered column triples for the middle band; bottom columns are forced complements.
 compatible.resize(d);for(int a=0;a<d;++a)for(int b=0;b<d;++b){auto t=parts[b];do{T bot{};bool ok=true;for(int i=0;i<3;++i){if(t[i]&parts[a][i])ok=false;bot[i]=all^t[i]^parts[a][i];}if(ok)compatible[a].emplace_back(b,part(bot));}while(std::next_permutation(t.begin(),t.end()));}
 }
 uint64_t completion(int v)const{int a=v/d,b=v%d;uint64_t ans=0;for(auto [m0,z0]:compatible[base])for(auto [m1,z1]:compatible[a])for(auto [m2,z2]:compatible[b])ans+=uint64_t(row_weight(m0,m1,m2))*row_weight(z0,z1,z2);return ans;}
};
// Independent plain backtracking. The only preprocessing is the local list of
// six possible assignments of a three-digit column. Every complete grid is
// visited individually; no class reduction, count memoization or products.
struct Plain {
 struct Order {unsigned rows;};
 std::array<int,9> top{},middle{},bottom{};
 std::array<std::array<Order,6>,1<<9> orders{};
 std::array<std::vector<int>,9> choices;
 std::vector<unsigned> lower_domain;
 uint64_t total=0,checksum=0;
 explicit Plain(const Bands& b,int v){
  for(int s=0;s<3;++s){auto p=b.parts[s==0?b.base:s==1?v/b.d:v%b.d];for(int c=0;c<3;++c)top[3*s+c]=p[c];}
  for(int m=0;m<=Bands::all;++m)if(std::popcount(unsigned(m))==3){int k=0;for(int a=m;a;a&=a-1){int x=a&-a;for(int b=m^x;b;b&=b-1){int y=b&-b;orders[m][k++]={unsigned(x)|(unsigned(y)<<9)|(unsigned(m^x^y)<<18)};}}for(int c=0;c<9;++c)if(!(m&top[c]))choices[c].push_back(m);}
 }
 // Enumerate actual column-permutation codes, not multiplicities. For a fixed
 // vector of column sets, each code specifies exactly one complete band.
 template<int C,bool Lower> void rows(unsigned used,unsigned code){
  if constexpr(C==9){
   if constexpr(Lower)lower_domain.push_back(code);
   else {
    // Visit each distinct full assignment at this leaf. The checksum depends
    // on both actual assignments, so this is not a count multiplication.
    for(unsigned z:lower_domain){uint64_t x=(uint64_t(code)<<27)|z;x^=x>>13;x*=x|1;checksum+=x^(x>>17);++total;}
   }
  } else {
   int m=Lower?bottom[C]:middle[C];
   for(unsigned k=0;k<6;++k){unsigned p=orders[m][k].rows;if(!(p&used))rows<C+1,Lower>(used|p,code|(k<<(3*C)));}
  }
 }
 template<int C> void columns(int box){
  if constexpr(C==9){lower_domain.clear();rows<0,true>(0,0);rows<0,false>(0,0);}
  else {if constexpr(C%3==0)box=0;for(int m:choices[C])if(!(m&box)){middle[C]=m;bottom[C]=Bands::all^top[C]^m;columns<C+1>(box|m);}}
 }
 uint64_t run(){columns<0>(0);return total;}
};
void symmetry_check(const Bands& b,int v,std::mt19937& rng){
 P id{};std::iota(id.begin(),id.end(),0);auto w=wreath(3);auto rp=perms(3);
 int orig[]={b.base,v/b.d,v%b.d};std::array<int,27> grid{};
 auto build=[&](auto&& self,int col,unsigned used)->bool{if(col==9)return true;int m=b.parts[orig[col/3]][col%3];for(int a=m;a;a&=a-1){int x=a&-a;for(int k=m^x;k;k&=k-1){int y=k&-k,z=m^x^y;unsigned pack=unsigned(x)|(unsigned(y)<<9)|(unsigned(z)<<18);if(!(used&pack)){grid[col]=std::countr_zero(unsigned(x));grid[9+col]=std::countr_zero(unsigned(y));grid[18+col]=std::countr_zero(unsigned(z));if(self(self,col+1,used|pack))return true;}}}return false;};
 require(build(build,0,0),"cannot construct band");
 for(int trial=0;trial<1000;++trial){P labels=id;std::shuffle(labels.begin(),labels.end(),rng);auto p=w[rng()%w.size()];auto r=rp[rng()%rp.size()];std::array<int,27> moved{};T sets[3]{};for(int i=0;i<3;++i)for(int c=0;c<9;++c)moved[9*r[i]+p[c]]=labels[grid[9*i+c]];
  for(int i=0;i<3;++i){int seen=0;for(int c=0;c<9;++c){int bit=1<<moved[i*9+c];require(!(seen&bit),"invalid transformed row");seen|=bit;sets[c/3][c%3]|=bit;}}
  int k=b.key(b.part(sets[0]),b.part(sets[1]),b.part(sets[2]));require(b.canon[k]==v,"symmetry mismatch");
 }
}
void crosscheck(const Bands& b,int k){require(k>=1&&size_t(k)<=b.reps.size(),"invalid crosscheck size");std::mt19937 rng(42);auto samples=b.reps;std::shuffle(samples.begin(),samples.end(),rng);samples.resize(k);std::vector<uint64_t> slow(k),fast(k),checksums(k);for(int i=0;i<k;++i){symmetry_check(b,samples[i],rng);fast[i]=b.completion(samples[i]);}std::vector<std::thread> threads;for(int i=0;i<k;++i)threads.emplace_back([&,i]{Plain p(b,samples[i]);slow[i]=p.run();checksums[i]=p.checksum;});for(auto& t:threads)t.join();for(int i=0;i<k;++i){std::cout<<"class="<<samples[i]<<" fast="<<fast[i]<<" backtracking="<<slow[i]<<" checksum="<<checksums[i]<<'\n';require(slow[i]==fast[i],"crosscheck mismatch");}std::cout<<"symmetry_checks="<<k*1000<<"\ncrosscheck=pass\n";}
std::vector<U> small_grids(){auto ps=placements(2);std::vector<U> result; // encode labelled grids in two bits per cell
 auto rec=[&](auto&& self,int d,U used,U code)->void{if(d==4){result.push_back(code);return;}for(U p:ps)if(!(p&used)){U t=p,z=code;while(t){int i=first(t);t&=t-1;z|=U(d)<<(2*i);}self(self,d+1,used|p,z);}};rec(rec,0,0,0);return result;}
uint64_t small_orbits(const std::vector<U>& grids){auto w=wreath(2);std::map<U,bool> keys;for(U x:grids){U best=~U(0);for(auto p:w)for(auto q:w)for(bool tr:{false,true}){auto g=cell_perm(p,q,4,tr);std::array<int,16> a{};for(int i=0;i<16;++i)a[g[i]]=int(x>>(2*i)&3);std::array<int,4> rel;rel.fill(-1);int next=0;U v=0;for(int i=0;i<16;++i){if(rel[a[i]]<0)rel[a[i]]=next++;v|=U(rel[a[i]])<<(2*i);}best=std::min(best,v);}keys[best]=true;}return keys.size();}
void print_answers(U total,U orbit){std::cout<<"total="<<decimal(total)<<"\nessentially_different="<<decimal(orbit)<<'\n';}
int main(int argc,char** argv){try{bool checkpoints=false;int size=9;int cross=0;for(int i=1;i<argc;++i){std::string arg=argv[i];if(arg=="--checkpoints")checkpoints=true;else if(arg=="--size"&&i+1<argc)size=std::stoi(argv[++i]);else if(arg=="--crosscheck"&&i+1<argc){cross=std::stoi(argv[++i]);require(cross>0,"invalid crosscheck size");}else throw std::runtime_error("invalid argument");}if(size==4){auto g=small_grids();U o=burnside(2,g.size(),false);require(o==small_orbits(g),"small orbit mismatch");print_answers(g.size(),o);return 0;}require(size==9,"unsupported size");auto start=Clock::now();Bands bands;auto timing=[&](const char* stage){auto now=Clock::now();if(checkpoints)std::cerr<<stage<<" ms="<<std::chrono::duration_cast<std::chrono::milliseconds>(now-start).count()<<'\n';start=now;};timing("band reduction");if(cross){crosscheck(bands,cross);return 0;}U band_sum=0,total_sum=0;for(size_t i=0;i<bands.reps.size();++i){int v=bands.reps[i];U w=U(bands.frequency[i])*bands.weight[v];band_sum+=w;total_sum+=w*bands.completion(v);}U scale=fact(3)*fact(3);U den=fact(3)*fact(3)*fact(3);require(band_sum*scale%den==0&&total_sum*scale%den==0,"box normalization");U fixed=band_sum*scale/den;U total=total_sum*scale/den*fact(9);timing("completion counting");if(checkpoints){std::cerr<<"reduction: unordered column digit partitions, digit relabelling and stack permutations\n";std::cout<<"band_count="<<decimal(fixed*fact(9))<<"\nband_count_fixed_box="<<decimal(fixed)<<"\nband_classes="<<bands.reps.size()<<"\nreduced_total="<<decimal(total/(fact(9)*72*72))<<"\nsymmetry_group_order="<<2*wreath(3).size()*wreath(3).size()<<std::endl;}U orbit=burnside(3,total,checkpoints);timing("Burnside");print_answers(total,orbit);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
