// Build the 171 literal templates and share their prefixes.
// At each step eliminate the new filtered row by forward rank-one updates.
// Only compare the currently available scalar inequalities, without interval clipping.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable checks
#endif
using word=std::int64_t;
using wide=__int128_t;
constexpr int last=102;
constexpr word R=word(1)<<57;
constexpr word V=185216721426152392LL;
constexpr wide H=(wide(795499761197667005LL)*1000000000+241578191);
static_assert((H>>32)==V);
constexpr word reg=2097152;
using Profile=std::array<int,58>;
using Row=std::array<word,52>;
struct Node {
    int child[3]={-1,-1,-1};
    word cnt[2]={};
    std::string path;
};
std::vector<Node> tree(1);
void build(){
    std::set<Profile> all;
    all.insert(Profile{});
    for(int f=1;f<=57;f++)for(int sign:{1,-1}){
        Profile a={};a[f]=sign;all.insert(a);
        for(int k=2*f;k<=57;k+=f)a[k]=a[k-f]*sign;
        all.insert(a);
    }
    assert(all.size()==171);
    for(auto a:all){
        int b=0;
        for(int k=1;k<=51;k++){
            int d=a[k]+1;
            if(tree[b].child[d]<0){
                tree[b].child[d]=int(tree.size());
                Node v;
                v.path=tree[b].path+"-0+"[d];
                tree.push_back(v);
            }
            b=tree[b].child[d];
        }
    }
}
Profile krow={2};
// seq, diff and twice hold e_j, d_j and b_j from section 4.
word seq[103],diff[103],twice[103];
word fit(wide t){assert(-wide(R)*60<t&&t<wide(R)*60);return word(t);}
word filtered(int k){
    return (R+word(wide(V)*V/R))*krow[k]-
           V*(krow[std::abs(k-1)]+krow[k+1]);
}
struct Elimination {
    Row a[52],value{};
    // Eliminate the new row with the candidate-dependent diagonal term deferred.
    bool row(int m,int parity,int sign){
        Row &z=a[m];
        z[0]=krow[m]*R-krow[m-1]*V+sign*diff[m+parity];
        for(int j=1;j<m;j++)z[j]=filtered(m-j)+sign*twice[m+j+parity];
        z[m]=filtered(0)+reg;
        for(int j=1;j<m;j++){
            if(z[j]<=-24*R||z[j]>=24*R)return false;
            word d=a[j][j];
            assert(d>0);
            wide d2=wide(z[m])+128-wide(z[j])*z[j]/d;
            if(d2<=-12*R-128*51)return false;
            z[m]=fit(d2);
            z[0]=fit(wide(z[0])-wide(z[j])*a[j][0]/d);
            for(int h=j+1;h<m;h++)
                z[h]=fit(wide(z[h])-wide(z[j])*a[h][j]/d);
        }
        assert(-24*R<z[0]&&z[0]<24*R);
        return true;
    }
    // Finish the pivot and update the integer part of the corner.
    bool eval(int m,int sign,word base,word newdiag){
        if(m==0){value[0]=(2+sign*newdiag)*R+1;return true;}
        Row &z=a[m];
        z[m]=base+sign*newdiag;
        if(z[m]<=0)return false;
        wide u=wide(value[m-1])+1-wide(z[0])*z[0]/z[m];
        if(u<=-R)return false;
        value[m]=fit(u);
        return true;
    }
} lo[2],hi[2];
// Test both currently available corner intervals for a common parameter.
bool consistent(int j){
    int a=j/2;
    word x=-lo[0].value[a],y=hi[0].value[a];
    if(x>=y||wide(x)*100000>=wide(R)*1286||wide(y)*100<=R)return false;
    if(!j)return true;
    int b=(j-1)/2;
    word p=-lo[1].value[b],q=hi[1].value[b];
    if(p>=q||wide(p)*100000>=wide(V+1)*1286||wide(q)*100<=V)return false;
    return wide(y)*(V+1)>wide(p)*R && wide(x)*V<wide(q)*R;
}
wide floorR(wide z){
    return z>=0?z/R:-((R-1-z)/R);
}
void visit(int v,int j);
void grow(int v,int j){
    int m=j/2,t=j%2;
    if(m&&(!hi[t].row(m,t,1)||!lo[t].row(m,t,-1)))return;
    word up=m?hi[t].a[m][m]:0,down=m?lo[t].a[m][m]:0;
    wide pred=j?H*seq[j-1]/(wide(1)<<32):0;
    word first=j?fit(floorR(pred-5*R))+1:-1;
    word end=j?-fit(floorR(-pred-5*R)):3;
    for(word x=end-1;x>=first;x--){
        if(x<=-(word(1)<<36)||x>=(word(1)<<36))continue;
        seq[j]=x;
        if(j)diff[j]=fit(wide(x)*R-pred);
        if(m)twice[j]=fit(wide(diff[j])-wide(V)*diff[j-1]/R);
        word z=m?twice[j]:x;
        if(hi[t].eval(m,1,up,z)&&lo[t].eval(m,-1,down,z)&&consistent(j))
            visit(v,j+1);
    }
}
word calls=0;
void visit(int v,int j){
    if(++calls>2000000){std::puts("limit");std::exit(1);}
    if(j>last){std::puts("survived");std::exit(2);}
    if(j)tree[v].cnt[j%2]++;
    if(j<=1||j%2)grow(v,j);
    else for(int d=0;d<3;d++)if(tree[v].child[d]>=0){
        krow[j/2]=d-1;
        grow(tree[v].child[d],j);
    }
}
int main(){
    build();
    visit(0,0);
    word counts[104]={1};
    for(const Node& v:tree)for(int s:{1,0})
        if(v.cnt[s])counts[2*v.path.size()+2-s]+=v.cnt[s];
    std::printf("shift trie %zu, nodes %lld, depths 98..103:",tree.size(),(long long)calls);
    for(int j=98;j<=103;j++)std::printf(" %lld",(long long)counts[j]);
    std::puts("");
    assert(tree.size()==4004 && calls==1131014 && counts[102]==2 && counts[103]==0);
}
