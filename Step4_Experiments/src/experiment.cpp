#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <filesystem>
using namespace std;
constexpr double PI=3.14159265358979323846; constexpr int N=10,M=30;
using X=array<double,M>; double sq(double x){return x*x;}
struct RNG{mt19937_64 g; RNG(int s):g(s){} double u(){return (g()>>11)*0x1.0p-53;} int i(int n){return int(u()*n);} };
struct Problem {string name; int d; double lo,hi,ref;};
const vector<Problem> P={
{"Sphere",30,-100,100,0},{"Schwefel222",30,-10,10,0},{"Schwefel12",30,-100,100,0},{"Schwefel221",30,-100,100,0},{"Rosenbrock",30,-30,30,0},{"Step",30,-100,100,0},{"Quartic",30,-1.28,1.28,0},{"Schwefel226",30,-500,500,0},{"Rastrigin",30,-5.12,5.12,0},{"Ackley",30,-32,32,0},{"Griewank",30,-600,600,0},{"Zakharov",30,-5,10,0},{"Levy",30,-10,10,0},{"DixonPrice",30,-10,10,0},{"SumSquares",30,-10,10,0},{"BentCigar",30,-100,100,0},{"Discus",30,-100,100,0},{"Booth",2,-10,10,0},{"Matyas",2,-10,10,0},{"Beale",2,-4.5,4.5,0},{"ThreeHumpCamel",2,-5,5,0},{"Branin",2,-5,15,0.39788735772973816},{"GoldsteinPrice",2,-2,2,3},{"PressureVessel",4,0,1,0},{"Spring",3,0,1,0},{"Step2_Sphere",5,-100,100,0},{"Step2_Rosenbrock",2,-2.048,2.048,0},{"Step2_Rastrigin",10,-600,600,0},{"Step2_Ackley",10,-32.768,32.768,0},{"Step2_Griewank",10,-600,600,0}};
pair<double,double> bounds(int p,int j){if(p==21)return j==0?make_pair(-5.,10.):make_pair(0.,15.); if(p==23)return j<2?make_pair(1.,99.):make_pair(10.,200.); if(p==24){double l[]={.05,.25,2},u[]={2,1.3,15};return {l[j],u[j]};}return {P[p].lo,P[p].hi};}
X init(int p,RNG&r){X x{};for(int j=0;j<P[p].d;j++){auto [l,u]=bounds(p,j);x[j]=l+(u-l)*r.u();}return x;}
void clip(int p,X&x){for(int j=0;j<P[p].d;j++){auto [l,u]=bounds(p,j);x[j]=clamp(x[j],l,u);}}
struct Val{double score,raw,viol;};
Val eval(int p,const X&x){int d=P[p].d;double z=0,s=0,q=1,a=x[0],b=x[1]; int type=p; if(p>=25){const int mapping[]={0,4,8,9,10};type=mapping[p-25];} switch(type){
case 0:for(int j=0;j<d;j++)z+=sq(x[j]);break;
case 1:for(int j=0;j<d;j++){z+=abs(x[j]);q*=abs(x[j]);}z+=q;break;
case 2:for(int j=0;j<d;j++){s+=x[j];z+=sq(s);}break;
case 3:for(int j=0;j<d;j++)z=max(z,abs(x[j]));break;
case 4:for(int j=0;j<d-1;j++)z+=100*sq(x[j+1]-sq(x[j]))+sq(x[j]-1);break;
case 5:for(int j=0;j<d;j++)z+=sq(floor(x[j]+.5));break;
case 6:for(int j=0;j<d;j++)z+=(j+1)*sq(sq(x[j]));break;
case 7:for(int j=0;j<d;j++)z+=418.9828872724338-x[j]*sin(sqrt(abs(x[j])));break;
case 8:for(int j=0;j<d;j++)z+=sq(x[j])+10*(1-cos(2*PI*x[j]));break;
case 9:for(int j=0;j<d;j++){z+=sq(x[j]);s+=cos(2*PI*x[j]);}z=-20*expm1(-.2*sqrt(z/d))-exp(1.)*expm1(s/d-1);break;
case 10:for(int j=0;j<d;j++){z+=sq(x[j])/4000;q*=cos(x[j]/sqrt(j+1.));}z+=1-q;break;
case 11:for(int j=0;j<d;j++){z+=sq(x[j]);s+=.5*(j+1)*x[j];}z+=sq(s)+sq(sq(s));break;
case 12:{double w=1+(a-1)/4;z=sq(sin(PI*w));for(int j=0;j<d-1;j++){w=1+(x[j]-1)/4;z+=sq(w-1)*(1+10*sq(sin(PI*w+1)));}w=1+(x[d-1]-1)/4;z+=sq(w-1)*(1+sq(sin(2*PI*w)));break;}
case 13:z=sq(a-1);for(int j=1;j<d;j++)z+=(j+1)*sq(2*sq(x[j])-x[j-1]);break;
case 14:for(int j=0;j<d;j++)z+=(j+1)*sq(x[j]);break;
case 15:z=sq(a);for(int j=1;j<d;j++)z+=1e6*sq(x[j]);break;
case 16:z=1e6*sq(a);for(int j=1;j<d;j++)z+=sq(x[j]);break;
case 17:z=sq(a+2*b-7)+sq(2*a+b-5);break;
case 18:z=.26*(sq(a)+sq(b))-.48*a*b;break;
case 19:z=sq(1.5-a+a*b)+sq(2.25-a+a*b*b)+sq(2.625-a+a*b*b*b);break;
case 20:z=2*sq(a)-1.05*sq(sq(a))+sq(a)*sq(sq(a))/6+a*b+sq(b);break;
case 21:z=sq(b-5.1/(4*PI*PI)*a*a+5/PI*a-6)+10*(1-1/(8*PI))*cos(a)+10;break;
case 22:z=(1+sq(a+b+1)*(19-14*a+3*a*a-14*b+6*a*b+3*b*b))*(30+sq(2*a-3*b)*(18-32*a+12*a*a+48*b-36*a*b+27*b*b));break;
case 23:{double t=round(a)*.0625,h=round(b)*.0625,r=x[2],l=x[3];z=.6224*t*r*l+1.7781*h*r*r+3.1661*t*t*l+19.84*t*t*r;double v=max(0.,.0193*r-t)/6.1875+max(0.,.00954*r-h)/6.1875+max(0.,1-(PI*r*r*l+4./3*PI*r*r*r)/1296000);return {v>0?1e6+v:z/10000,z,v};}
case 24:{double w=a,c=b,n=x[2];z=(n+2)*c*w*w;double v;if(c<=w)v=1+(w-c);else v=max(0.,1-c*c*c*n/(71785*sq(sq(w))))+max(0.,(4*c*c-w*c)/(12566*(c*w*w*w-sq(sq(w))))+1/(5108*w*w)-1)+max(0.,1-140.45*w/(c*c*n))+max(0.,(w+c)/1.5-1);return {v>0?1e6+v:z/.01,z,v};}
}return {max(0.,z-P[p].ref),z,0};}
const vector<string> ALG={"ABC","SAL-ABC","PSO","GWO","WOA","DE","FixedHalf","FES-ABC-25","FES-ABC-50","FES-ABC-75","DIV-ABC","Fixed75"};
struct Run{int p,m,seed,used=0,hit,scouts=0,reduced=0,cycles=0,limit_final=0,limit_count=0;double ms,alpha=0.0,limit_sum=0.0,mean_limit=0.0;Val best{INFINITY,INFINITY,INFINITY};X bx{};vector<double> trace;};
Run optimize(int p,int m,int seed,int B,int W=25,double delta=.001){auto start=chrono::steady_clock::now();Run o;o.p=p;o.m=m;o.seed=seed;o.hit=B+1;int d=P[p].d;int L0=N*d;if(m==7)o.alpha=0.25;else if(m==8)o.alpha=0.50;else if(m==9)o.alpha=0.75;RNG r(seed);array<X,N> x{},v{},pb{};array<Val,N> f{},pf{};array<int,N> trial{};int interval=B/100; auto evaluate=[&](const X&y){Val t=eval(p,y);++o.used;if(t.score<o.best.score){o.best=t;o.bx=y;}if(o.best.score<=.001&&o.hit==B+1)o.hit=o.used;if(o.used%interval==0||o.used==B)o.trace.push_back(o.best.score);return t;};
for(int i=0;i<N;i++){x[i]=init(p,r);f[i]=evaluate(x[i]);pb[i]=x[i];pf[i]=f[i];}
if(m==0||m==1||m==6||m>=7){vector<double> hist{o.best.score};auto search=[&](int i){int k=r.i(N-1);if(k>=i)k++;int j=r.i(d);X y=x[i];y[j]+= (2*r.u()-1)*(x[i][j]-x[k][j]);auto [l,u]=bounds(p,j);y[j]=clamp(y[j],l,u);Val a=evaluate(y);if(a.score<f[i].score){x[i]=y;f[i]=a;trial[i]=0;}else trial[i]++;};
for(int t=1;o.used<B;t++){int L=L0;if(m==6||(m==1&&t>W&&(hist[t-1-W]-hist[t-1])/max(abs(hist[t-1-W]),1e-12)<delta)){L=max(1,(L0+1)/2);}for(int i=0;i<N&&o.used<B;i++)search(i);array<double,N> cum{};double sum=0;for(int i=0;i<N;i++){sum+=1/(1+f[i].score);cum[i]=sum;}for(int b=0;b<N&&o.used<B;b++){double u=r.u()*sum;int i=upper_bound(cum.begin(),cum.end(),u)-cum.begin();search(min(i,N-1));}if(m>=7&&m<=9){double progress=min(1.0,double(o.used)/B);L=max(1,int(lround(L0*(1.0-o.alpha*progress))));}if(m==10){double div=0;for(int j=0;j<d;j++){auto [lo,hi]=bounds(p,j);double mu=0,ss=0;for(int k=0;k<N;k++)mu+=x[k][j]/N;for(int k=0;k<N;k++)ss+=sq((x[k][j]-mu)/(hi-lo))/N;div+=2*sqrt(ss)/d;}L=max(1,int(lround(L0*(0.5+0.5*clamp(div,0.,1.)))));}if(m==11)L=max(1,int(lround(.75*L0)));if(L<L0)o.reduced++;o.limit_sum+=L;o.limit_count++;o.limit_final=L;int i=max_element(trial.begin(),trial.end())-trial.begin();if(o.used<B&&trial[i]>=L){x[i]=init(p,r);f[i]=evaluate(x[i]);trial[i]=0;o.scouts++;}hist.push_back(o.best.score);o.cycles=t;}}
else {while(o.used<B){double progress=double(o.used)/B,a=2*(1-progress);auto old=x;auto oldf=f;auto global=o.bx;array<int,N> order{};iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](int i,int j){return oldf[i].score<oldf[j].score;});for(int i=0;i<N&&o.used<B;i++){X y=old[i];if(m==2){for(int j=0;j<d;j++){auto [l,u]=bounds(p,j);double vmax=.2*(u-l);v[i][j]=clamp((.9-.5*progress)*v[i][j]+2*r.u()*(pb[i][j]-old[i][j])+2*r.u()*(global[j]-old[i][j]),-vmax,vmax);y[j]+=v[i][j];}}
else if(m==3){for(int j=0;j<d;j++){double s=0;for(int k=0;k<3;k++){double A=a*(2*r.u()-1),C=2*r.u(),lead=old[order[k]][j];s+=lead-A*abs(C*lead-old[i][j]);}y[j]=s/3;}}
else if(m==4){double A=a*(2*r.u()-1),C=2*r.u(),l=2*r.u()-1,pick=r.u();X leader=abs(A)<1?global:old[r.i(N)];for(int j=0;j<d;j++)y[j]=pick<.5?leader[j]-A*abs(C*leader[j]-old[i][j]):global[j]+abs(global[j]-old[i][j])*exp(l)*cos(2*PI*l);}
else{int j1,j2,j3;do{j1=r.i(N);}while(j1==i);do{j2=r.i(N);}while(j2==i||j2==j1);do{j3=r.i(N);}while(j3==i||j3==j1||j3==j2);int forced=r.i(d);for(int j=0;j<d;j++)if(j==forced||r.u()<.9)y[j]=old[j1][j]+.5*(old[j2][j]-old[j3][j]);}clip(p,y);Val k=evaluate(y);if(m!=5||k.score<oldf[i].score){x[i]=y;f[i]=k;}if(m==2&&k.score<pf[i].score){pb[i]=y;pf[i]=k;}}o.cycles++;}}
if(o.limit_count>0)o.mean_limit=o.limit_sum/o.limit_count;o.ms=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count();return o;}
int main(int argc,char**argv){int B=argc>1?stoi(argv[1]):40000,R=argc>2?stoi(argv[2]):30;string out=argc>3?argv[3]:"results";if(B<100||B%100||B>40000||R<1)return 2;filesystem::create_directories(out);if(argc>4&&string(argv[4])=="test"){for(int p=0;p<23;p++){
    X x{}; if(p==4||p==12) x.fill(1.0); if(p==7)x.fill(420.9687462275036);
    if(p==13){x[0]=1;for(int j=1;j<P[p].d;j++)x[j]=sqrt(x[j-1]/2);}
    if(p==17)x={1,3}; if(p==19)x={3,.5}; if(p==21)x={PI,2.275}; if(p==22)x={0,-1};
    if(eval(p,x).score>1e-8){cerr<<"Objective test failed: "<<P[p].name<<"\n";return 3;}
}
X pv{13,7,42.0,178.0},spring{.052,.36,11.3};
if(eval(23,pv).viol>0 || eval(24,spring).viol>0){cerr<<"Engineering feasibility test failed\n";return 4;}
X bad{1,1,10,10}; if(eval(23,bad).viol<=0)return 5;
bad={.05,.25,2};if(eval(24,bad).viol<=0)return 6;
for(int p=25;p<30;p++){X x{};if(p==26)x.fill(1.0);if(eval(p,x).score>1e-8)return 7;}cout<<"28 objective and 4 engineering feasibility tests passed\n";return 0;}
int total=P.size()*ALG.size()*R;vector<Run> runs(total);
#pragma omp parallel for schedule(dynamic)
for(int k=0;k<total;k++){int p=k/(ALG.size()*R),m=(k/R)%ALG.size(),s=100+k%R;runs[k]=optimize(p,m,s,B);}
ofstream a(out+"/all_runs.csv"),b(out+"/traces.csv"),c(out+"/problems.csv");a<<"problem,algorithm,seed,evaluations,cycles,score,objective,violation,hit,scouts,reduced_cycles,wall_ms,x,alpha,mean_limit,final_limit\n";b<<"problem,algorithm,seed";for(int j=1;j<=100;j++)b<<","<<j*B/100;b<<"\n";c<<"problem,dimension,bounds,reference\n";for(int p=0;p<(int)P.size();p++){c<<P[p].name<<","<<P[p].d<<",\"";for(int j=0;j<P[p].d;j++){auto [l,u]=bounds(p,j);if(j)c<<";";c<<l<<":"<<u;}c<<"\","<<setprecision(17)<<P[p].ref<<"\n";}for(auto&o:runs){a<<setprecision(17)<<P[o.p].name<<","<<ALG[o.m]<<","<<o.seed<<","<<o.used<<","<<o.cycles<<","<<o.best.score<<","<<o.best.raw<<","<<o.best.viol<<","<<o.hit<<","<<o.scouts<<","<<o.reduced<<","<<o.ms<<",\"";for(int j=0;j<P[o.p].d;j++){if(j)a<<";";a<<o.bx[j];}a<<"\","<<o.alpha<<","<<o.mean_limit<<","<<o.limit_final<<"\n";b<<setprecision(17)<<P[o.p].name<<","<<ALG[o.m]<<","<<o.seed;for(int j=0;j<100;j++)b<<","<<(j<(int)o.trace.size()?o.trace[j]:o.best.score);b<<"\n";}cout<<total<<" runs completed.\n";return 0;}
