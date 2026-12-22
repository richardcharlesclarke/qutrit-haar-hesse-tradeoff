// Independent evaluation: optimise over adaptive trees of 3 Paulis on 4 qutrits, working with stabilizer codes and
// characteristic functions (not decoded columns). Modes u,v,w' of the canonical sector k=1.
#include <cstdio>
#include <complex>
#include <vector>
#include <array>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <thread>
using namespace std; typedef complex<double> C; typedef array<int,8> V8;
static C om[3];
static int p3[9];
static int enc(const V8&g){int x=0;for(int i=0;i<8;i++)x=x*3+g[i];return x;}
static V8 dec(int x){V8 g;for(int i=7;i>=0;i--){g[i]=x%3;x/=3;}return g;}
static int symp(const V8&a,const V8&b){int s=0;for(int i=0;i<4;i++)s+=a[i]*b[4+i]+2*a[4+i]*b[i];return s%3;}
static V8 add(const V8&a,const V8&b,int k=1){V8 c;for(int i=0;i<8;i++)c[i]=(a[i]+k*b[i])%3;return c;}
static vector<C> Cuu(6561),Cvv(6561),Cww(6561),Cvw(6561);
int main(){
  for(int k=0;k<3;k++)om[k]=polar(1.0,2*M_PI*k/3);
  vector<C>u(81),v(81),w(81);
  double nv=0,nw=0;
  for(int x=0;x<81;x++){int a=x/27,b=x/9%3,c=x/3%3,d=x%3;int wd[6]={0,a,b,c,d,(12-a-b-c-d)%3};int n[3]={0,0,0};for(int q:wd)n[q]++;
    int s[3]={n[0],n[1],n[2]};sort(s,s+3);
    if(s[2]==6)u[x]=1; else if(s[0]==0&&s[1]==3){int m=0;while(n[m])m++;v[x]=om[(3-m)%3];nv++;}
    else if(s[2]==4){int m=0;while(n[m]!=4)m++;w[x]=om[(3-m)%3];nw++;}
  }
  printf("norms v %g w %g\n",nv,nw);
  for(int g=0;g<6561;g++){V8 h=dec(g);int rs=0;for(int i=0;i<4;i++)rs+=h[i]*h[4+i];
    C a=0,b=0,c=0,d=0;for(int x=0;x<81;x++){int y[4]={x/27,x/9%3,x/3%3,x%3};int sx=0,z=0;for(int i=0;i<4;i++){sx+=h[4+i]*y[i];z=z*3+(y[i]+h[i])%3;}
      C ph=om[(sx+2*rs)%3];a+=conj(u[z])*ph*u[x];b+=conj(v[z])*ph*v[x];c+=conj(w[z])*ph*w[x];d+=conj(v[z])*ph*w[x];}
    Cuu[g]=a;Cvv[g]=b/20.0;Cww[g]=c/30.0;Cvw[g]=d/sqrt(600.0);}
  // projective roots
  vector<int> roots;vector<int> rid(6561,-1);
  for(int g=1;g<6561;g++){V8 h=dec(g);int i=0;while(!h[i])i++;if(h[i]==1){rid[g]=roots.size();roots.push_back(g);}}
  // F3^4 tables, symplectic form <h1,h2>=1,<h3,h4>=1
  auto d4=[](int x){array<int,4>a={x/27,x/9%3,x/3%3,x%3};return a;};auto e4=[](array<int,4>a){return a[0]*27+a[1]*9+a[2]*3+a[3];};
  static int A4[81][81];for(int x=0;x<81;x++)for(int y=0;y<81;y++){auto a=d4(x),b=d4(y);for(int i=0;i<4;i++)a[i]=(a[i]+b[i])%3;A4[x][y]=e4(a);}
  auto s4=[&](int x,int y){auto a=d4(x),b=d4(y);return (a[0]*b[1]+2*a[1]*b[0]+a[2]*b[3]+2*a[3]*b[2])%3;};
  vector<int> H;for(int x=1;x<81;x++){auto a=d4(x);int i=0;while(!a[i])i++;if(a[i]==1)H.push_back(x);}
  vector<array<int,4>> L(H.size());
  for(size_t q=0;q<H.size();q++){int h=H[q];vector<char>seen(81,0);seen[0]=seen[h]=seen[A4[h][h]]=1;int c=0;
    for(int g=1;g<81;g++)if(!seen[g]&&!s4(h,g)){L[q][c++]=g;for(int m=1;m<3;m++){int mg=m==1?g:A4[g][g];for(int t=0,th=0;t<3;t++,th=A4[th][h])seen[A4[mg][th]]=1;}}
    if(c!=4){puts("bad");return 1;}}
  const int NW=9;double W[NW][2]={{1,0},{0,1},{1,1},{7,3},{2,1},{1,2},{1,4},{3,1},{5,3}};
  int NT=2;vector<vector<array<array<double,NW>,3>>> bestT(NT);
  vector<long long> nleaf(NT,0),nok(NT,0),nL2(NT,0);
  auto work=[&](int T){auto&best=bestT[T];best.resize(roots.size());for(auto&b:best)for(auto&c:b)c.fill(0);
    for(size_t r1=T;r1<roots.size();r1+=NT){V8 e1=dec(roots[r1]);
      // canonical: r1 is smallest root id in L2
      for(size_t r2=r1+1;r2<roots.size();r2++){V8 e2=dec(roots[r2]);if(symp(e1,e2))continue;
        int o[2];bool canon=true;for(int m=1;m<3;m++){V8 z=add(e1,e2,m);int id=rid[enc(z)];if(id<0){id=rid[enc(add(z,z))];}o[m-1]=id;if(id<(int)r2)canon=false;}
        if(!canon)continue; nL2[T]++;
        // symplectic complement basis
        vector<V8> hs;V8 pend; int st=0;
        // collect vectors orthogonal to e1,e2; Gram-Schmidt
        V8 h1,h2,h3,h4;
        for(int g=1;g<6561;g++){V8 x=dec(g);if(symp(e1,x)||symp(e2,x))continue;
          if(st==0){bool in=false;for(int a=0;a<3&&!in;a++)for(int b=0;b<3;b++){V8 y;for(int i=0;i<8;i++)y[i]=(a*e1[i]+b*e2[i])%3;if(y==x){in=true;break;}}if(in)continue;h1=x;st=1;}
          else if(st==1){int s=symp(h1,x);if(!s)continue;h2=x;if(s==2)h2=add(x,x);st=2;}
          else{ // project out h1,h2: x - <x,h2>... 
            int a=symp(h1,x),b=symp(h2,x);V8 y=add(x,h2,(3-a)%3);y=add(y,h1,b); // <h1,y>=a-a=0;<h2,y>=b+b*<h2,h1>=b-b=0
            if(st==2){bool in=false;for(int p=0;p<3&&!in;p++)for(int q=0;q<3;q++){V8 z;for(int i=0;i<8;i++)z[i]=(p*e1[i]+q*e2[i])%3;if(z==y){in=true;break;}}if(in)continue;h3=y;st=3;}
            else{int s=symp(h3,y);if(!s)continue;h4=s==2?add(y,y):y;st=4;break;}}}
        int base[81];for(int g=0;g<81;g++){auto a=d4(g);V8 z;for(int i=0;i<8;i++)z[i]=(a[0]*h1[i]+a[1]*h2[i]+a[2]*h3[i]+a[3]*h4[i])%3;base[g]=enc(z);}
        int idx[81][9];for(int g=0;g<81;g++){V8 z=dec(base[g]);for(int a=0;a<3;a++)for(int b=0;b<3;b++){V8 y;for(int i=0;i<8;i++)y[i]=(z[i]+a*e1[i]+b*e2[i])%3;idx[g][a*3+b]=enc(y);}}
        double T2[9][NW];
        for(int l1=0;l1<3;l1++)for(int l2=0;l2<3;l2++){double*t2=T2[l1*3+l2];for(int q=0;q<NW;q++)t2[q]=0;
          C ph[9];for(int a=0;a<3;a++)for(int b=0;b<3;b++)ph[a*3+b]=om[(9-(l1*a+l2*b)%3)%3]/9.0;
          C z1=0,z2=0;for(int s=0;s<9;s++){z1+=ph[s]*Cvv[idx[0][s]];z2+=ph[s]*Cww[idx[0][s]];}
          if(z1.real()+z2.real()<1e-9)continue;
          C Fu[81],Fv[81],Fw[81],Fx[81];
          for(int g=0;g<81;g++){C a=0,b=0,c=0,d=0;for(int s=0;s<9;s++){int i=idx[g][s];a+=ph[s]*Cuu[i];b+=ph[s]*Cvv[i];c+=ph[s]*Cww[i];d+=ph[s]*Cvw[i];}Fu[g]=a;Fv[g]=b;Fw[g]=c;Fx[g]=d;}
          for(size_t q=0;q<H.size();q++){int h=H[q],hh=A4[h][h];double sv=0,sw=0;
            for(int j=0;j<3;j++){C p1=om[(3-j)%3],p2=om[(6-2*j)%3];nleaf[T]++;
              auto pr=[&](C*F,int g){return (F[g]+p1*F[A4[g][h]]+p2*F[A4[g][hh]])/3.0;};
              if(pr(Fu,0).real()>1e-7)continue;double pv=pr(Fv,0).real(),pw=pr(Fw,0).real();if(pv+pw<1e-7)continue;
              if(abs(norm(pr(Fx,0))-pv*pw)>1e-7)continue;
              C*F=pv>1e-7?Fv:Fw;double n=pv>1e-7?pv:pw;int neg=0,pos=0;
              for(int m=0;m<4;m++){C c=pr(F,L[q][m])/n;C c3=c*c*c;if(abs(c3-0.125)<1e-5)pos++;else if(abs(c3+0.125)<1e-5)neg++;}
              if(neg!=1||pos!=3)continue;nok[T]++;sv+=pv;sw+=pw;}
            for(int k=0;k<NW;k++)t2[k]=max(t2[k],W[k][0]*sv+W[k][1]*sw);}
        }
        // update the four roots
        int al[4][2]={{1,0},{0,1},{1,1},{1,2}};int ids[4]={(int)r1,(int)r2,o[0],o[1]};
        for(int f=0;f<4;f++){ // vector a*e1+b*e2 = +-root ; sign irrelevant up to relabelling outcomes, applied consistently
          V8 z;for(int i=0;i<8;i++)z[i]=(al[f][0]*e1[i]+al[f][1]*e2[i])%3;int sg=rid[enc(z)]>=0?1:2;
          for(int k=0;k<NW;k++){double s[3]={0,0,0};for(int l1=0;l1<3;l1++)for(int l2=0;l2<3;l2++)s[sg*(al[f][0]*l1+al[f][1]*l2)%3]+=T2[l1*3+l2][k];
            for(int j=0;j<3;j++)best[ids[f]][j][k]=max(best[ids[f]][j][k],s[j]);}}
      }}};
  vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work,t);for(auto&t:th)t.join();
  long long a=0,b=0,c=0;for(int t=0;t<NT;t++){a+=nleaf[t];b+=nok[t];c+=nL2[t];}
  printf("isotropic planes %lld (expect 298480), leaves %lld, accepted %lld\n",c,a,b);
  for(int k=0;k<NW;k++){double m=0;int cnt=0;for(size_t r=0;r<roots.size();r++){double s=0;for(int j=0;j<3;j++){double x=0;for(int t=0;t<NT;t++)x=max(x,bestT[t][r][j][k]);s+=x;}if(s>m+1e-7){m=s;cnt=1;}else if(s>m-1e-7)cnt++;}
    double A=W[k][0]*.6+W[k][1]*.8,B=W[k][0]*11/15.+W[k][1]*22/45.;
    printf("weights (v %g, w %g): max %.9f  protocolA %.9f protocolB %.9f  best roots %d\n",W[k][0],W[k][1],m,A,B,cnt);}
}
