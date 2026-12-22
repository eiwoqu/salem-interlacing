// Shared orthogonal-polynomial recursion for four rational boundary points.
// All powers ordinary, low coefficient first.
#include <gmpxx.h>
#include <cassert>
#ifdef NDEBUG
#error Enable assertions
#endif
#include <iostream>
#include <vector>
#include <algorithm>
#include <array>
using namespace std;
using Z=mpz_class;
using Poly=vector<Z>;
using Values=array<Z,4>;
Z floorq(const Z &x,const Z &y) {
    Z t; mpz_fdiv_q(t.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());return t;
}
struct Bounds {
    Z lo,hi;
    bool haveL=false,haveH=false;
    bool add(const Z&v,const Z&w,int sign=1) {
        // v + w*t > 0 for sign positive.
        if(w==0)return sign*v>0;
        if(sign*w>0) {
            Z a=floorq(-v,w)+1;
            if(!haveL||a>lo)lo=a;
            haveL=true;
        }else{
            Z a=-floorq(v,w)-1;
            if(!haveH||a<hi)hi=a;
            haveH=true;
        }
        return !haveH || !haveL || hi>=lo;
    }
};
struct Tree {
    static constexpr int D=164, fd=22;
    long long tot=0;

    vector<Poly> Cheb;
    Z tailmax=0;
    long long leaves=0,zeroforms=0,singleforms=0,combforms=0;
    long long kernel_checks=0,kernel_Fdiv=0;
    void init_audit(){
        Cheb.resize(D+1);Cheb[0]={2};
        for(int n=1;n<=D;n++){
            Cheb[n].resize(n+1);
            for(int j=0;j<=n/2;j++){
                Z z;mpz_bin_uiui(z.get_mpz_t(),n-j,j);z*=n;
                assert(mpz_divisible_ui_p(z.get_mpz_t(),n-j));z/=n-j;
                Cheb[n][n-2*j]=(j&1)?-z:z;
            }
        }
    }
    void leaf(){
        ++leaves;constexpr int span=57;Poly c(span+1);c[0]=2;
        for(int n=1;n<=span;n++)for(int j=0;j<=n;j++)c[n]+=Cheb[n][j]*S[j];
        int f=1;while(f<=span&&c[f]==0)++f;
        bool zero=(f>span),single=false,comb=false;
        if(!zero && (c[f]==1||c[f]==-1)){
            single=true;for(int n=f+1;n<=span;n++)if(c[n]!=0)single=false;
            comb=true;
            for(int n=1;n<=span;n++){
                Z expected=0;
                if(n%f==0)expected=((n/f)&1)?c[f]:Z(1);
                if(c[n]!=expected)comb=false;
            }
        }
        assert(zero||single||comb);
        if(zero)++zeroforms;else if(single)++singleforms;else if(comb)++combforms;
        Z tail=0;for(int j=0;j<=D;j++)tail+=Cheb[D][j]*S[j];
        if(tail>tailmax)tailmax=tail;
    }
    void check_kernel(int n){
        ++kernel_checks;
        const Poly &p=P[n];const Z &delta=p.back();
        assert(delta>0);
        Poly rem=p;
        assert(int(F.size()) == fd+1);
        for(int j=n;j>=fd;j--){
            Z a=rem[j];
            for(int k=0;k<=fd;k++)rem[j-fd+k]-=a*F[k];
        }
        bool divides=true;for(const auto &a:rem)if(a!=0)divides=false;
        if(divides)++kernel_Fdiv;
    }


    // den is the scale of the endpoints. D is the final moment index.
    // S[j] = s_j, del[n] = Delta_n, P[n] = p_n, Y[n][i] = den^n p_n(y_i).
    Z den,den2;
    Values y;
    Poly F,S,del;
    vector<Poly> P;
    vector<Values> Y;
    bool enter(int j) {
        ++tot;
        if(j>D){leaf();return false;}
        return true;
    }
    // Choose moment 2l, given all moments through 2l-1.
    void even(int l) {
        if(!enter(2*l))return;
        const Z &d=del[l];const Poly &p=P[l];assert(d==p[l]);
        Z t=0;
        for(int i=0;i<l;i++)t+=p[i]*S[l+i];
        if(mpz_divisible_p(t.get_mpz_t(),d.get_mpz_t()))check_kernel(l);
        Bounds bd;
        const auto &A=Y[l],&B=Y[l-1];
        if(!bd.add(t,d))return;
        // Two-point evaluation determinant, up to a positive factor.
        auto test=[&](int i,int j,int sign){
            Z k=den2*(B[i]*A[j]-A[i]*B[j]);
            return bd.add(d*(y[j]-y[i])*A[i]*A[j]+t*k,d*k,sign);
        };
        if(!test(0,3,(l&1)?-1:1))return;
        if(!test(1,2,1))return;
        assert(bd.haveL&&bd.haveH);
        for(Z v=bd.lo;v<=bd.hi;v++){
            del[l+1]=t+d*v;S[2*l]=v;
            odd(l);
        }
    }
    // The next evaluation vector times d^2 is V + s_(2l+1) W.
    void odd(int l){
        if(!enter(2*l+1))return;
        const Z &d=del[l],&a=del[l+1];assert(a>0&&d>0);
        const Poly &p=P[l];
        const auto &A=Y[l];
        Z b=0;
        for(int i=0;i<l;i++)b+=p[i]*S[l+1+i];
        b*=d;
        if(l>0)b+=p[l-1]*a;
        Z q=d*d,m=d*a,h=a*a;
        Values V,W;
        for(int t=0;t<4;t++){
            V[t]=(m*y[t]-den*b)*A[t];
            if(l>0)V[t]-=den2*h*Y[l-1][t];
            W[t]=-den*q*A[t];
        }
        Bounds bd;
        if(!bd.add(V[0],W[0],(l&1)?1:-1)||!bd.add(V[3],W[3]))return;
        assert(bd.haveL&&bd.haveH);
        if(l>0 && bd.lo<=bd.hi) {
            // Cofactors of the third column for the cubic weight.
            Z r0=(A[1]*V[2]-A[2]*V[1])*y[0];
            Z r1=(A[2]*V[0]-A[0]*V[2])*y[1];
            Z r2=(A[0]*V[1]-A[1]*V[0])*y[2];
            if(!bd.add(r0*V[0]+r1*V[1]+r2*V[2],r0*W[0]+r1*W[1]+r2*W[2],(l&1)?-1:1))return;
        }
        for(Z v=bd.lo;v<=bd.hi;v++){
            S[2*l+1]=v;
            Z T=b+q*v;
            Poly &u=P[l+1];u.resize(l+2);
            for(int i=0;i<=l;i++){
                Z z=-T*p[i];
                if(i>0)z+=m*p[i-1];
                if(i<l)z-=h*P[l-1][i];
                assert(mpz_divisible_p(z.get_mpz_t(),q.get_mpz_t()));
                mpz_divexact(u[i].get_mpz_t(),z.get_mpz_t(),q.get_mpz_t());
            }
            u[l+1]=a;
            for(int t=0;t<4;t++){
                Z z=V[t]+v*W[t];
                assert(mpz_divisible_p(z.get_mpz_t(),q.get_mpz_t()));
                mpz_divexact(Y[l+1][t].get_mpz_t(),z.get_mpz_t(),q.get_mpz_t());
            }
            even(l+1);
        }
    }
    void run(){
        Z lo,hi,e;
        cin>>den>>lo>>hi>>e;
        F.resize(fd+1);for(auto &x:F)cin>>x;
        assert(cin && F.back()==1 && den>0 && lo>2*den+e && hi>lo && e>0);
        S.resize(D+2);S[0]=1;
        del.resize(D+3);del[0]=del[1]=1;P.resize(D+3);P[0]={1};
        Y.resize(D+3);Y[0]={1,1,1,1};
        y={-2*den-e,2*den+e,lo,hi};den2=den*den;
        init_audit();odd(0);
        cout<<"prefix nodes "<<tot<<", integral boundaries "<<kernel_checks
            <<", divisible by F "<<kernel_Fdiv<<endl;
        cout<<"leaves "<<leaves<<", forms "<<zeroforms<<' '<<singleforms
            <<' '<<combforms<<", maximum "<<tailmax<<endl;
        assert(tot==4949776 && kernel_checks==70566 && kernel_Fdiv==0);
        assert(leaves==70913 && zeroforms==56272 && singleforms==12812
               && combforms==1829 && tailmax==319553);
    }
};
int main(){Tree t;t.run();}
