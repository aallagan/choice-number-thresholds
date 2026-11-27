// Exhaustive incidence enumeration; singleton multiplicities are determined by row sums.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
int k,l,m,full; vector<int> S, edgeS, tripleS; vector<uint64_t> edgeMask, disjointEdge; vector<uint64_t> match3; vector<vector<int>> perms; vector<int> degree, active; string z; unordered_set<string> seen; long long raw=0,orbits=0;
void leaf(){ ++raw; if(seen.count(z))return; ++orbits; string best=z; for(auto &p:perms){string w(S.size(),0); for(int i:active)w[p[i]]=z[i]; seen.insert(w); if(w>best)best=w;} for(unsigned char c:best)cout<<char('0'+c);cout<<'\n'; }
void rec(int start,uint64_t E){
 leaf();
 for(int j=start;j<(int)S.size();++j){int s=S[j],cap=l;for(int i=0;i<m;++i)if(s>>i&1)cap=min(cap,l-degree[i]); if(!cap)continue;
 uint64_t F=E|edgeMask[j];bool ok=true;
 if(k==2){for(auto x:match3)if((F&x)==x){ok=false;break;} if(ok){if(__builtin_popcount((unsigned)s)==3 && (F&disjointEdge[j]))ok=false;for(int i:active)if(__builtin_popcount((unsigned)S[i])==3 && (F&disjointEdge[i])){ok=false;break;}}}
 else {for(int i:active)if((S[i]|s)==full){ok=false;break;}}
 if(!ok)continue; active.push_back(j); for(int c=1;c<=cap;++c){z[j]=c;for(int i=0;i<m;++i)if(s>>i&1)++degree[i];rec(j+1,F);}for(int i=0;i<m;++i)if(s>>i&1)degree[i]-=cap;z[j]=0;active.pop_back();
 }
}
void comb(int left,int start,int mask,vector<int>& out){if(!left){out.push_back(mask);return;}for(int i=start;i<=m-left;++i)comb(left-1,i+1,mask|(1<<i),out);}
int main(int argc,char**argv){if(argc!=3)return 1;k=stoi(argv[1]);l=stoi(argv[2]);m=k+l;if(!((k==2&&(l==3||l==4))||(k==3&&l==3)))return 2;full=(1<<m)-1;
 for(int r=k+1;r>=2;--r)comb(r,0,0,S);comb(2,0,0,edgeS);for(int i=0;i<(int)edgeS.size();++i)for(int j=i+1;j<(int)edgeS.size();++j)for(int h=j+1;h<(int)edgeS.size();++h)if(__builtin_popcount((unsigned)(edgeS[i]|edgeS[j]|edgeS[h]))==6)match3.push_back((1ULL<<i)|(1ULL<<j)|(1ULL<<h));
 for(int s:S){uint64_t E=0,D=0;for(int i=0;i<(int)edgeS.size();++i){if((s&edgeS[i])==edgeS[i])E|=1ULL<<i;if(!(s&edgeS[i]))D|=1ULL<<i;}edgeMask.push_back(E);disjointEdge.push_back(D);}
 vector<int> p(m);for(int i=0;i<m;++i)p[i]=i;do{vector<int> mp;for(int s:S){int t=0;for(int i=0;i<m;++i)if(s>>i&1)t|=1<<p[i];mp.push_back(find(S.begin(),S.end(),t)-S.begin());}perms.push_back(mp);}while(next_permutation(p.begin(),p.end()));
 degree.assign(m,0);z.assign(S.size(),0);rec(0,0);cerr<<"raw="<<raw<<" orbits="<<orbits<<"\n";
}
