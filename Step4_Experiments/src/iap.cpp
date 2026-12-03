// Component-level comparison: individual abandonment probability, Chen et al. (2023), Eqs. 9-12.
// This is not a reproduction of their complete UAV/OABC algorithm.
#define main original_experiment_main
#include "experiment.cpp"
#undef main

array<double,N> abandonment_probabilities(const array<X,N>& x,const array<int,N>& trial,int d){
    array<double,N> e{},p{}; X center{};
    for(int j=0;j<d;j++) for(int i=0;i<N;i++) center[j]+=x[i][j]/N;
    for(int i=0;i<N;i++){
        double dis=0.;for(int j=0;j<d;j++) dis+=abs(x[i][j]-center[j])/d;
        // Numerical guards are adaptation decisions, not claimed as equations from the paper.
        e[i]=trial[i]/max(dis,1e-12);
    }
    auto [lo,hi]=minmax_element(e.begin(),e.end());
    if(*hi>*lo) for(int i=0;i<N;i++) p[i]=clamp((e[i]-*lo)/(*hi-*lo),0.,1.);
    return p; // zero probabilities if all E_i are equal
}
Run optimize_iap(int p,int seed,int B){
    auto start=chrono::steady_clock::now(); Run o; o.p=p;o.seed=seed;o.m=12;o.hit=B+1;
    int d=P[p].d; RNG r(seed); array<X,N>x{};array<Val,N>f{};array<int,N>trial{};
    int interval=B/100;
    auto evaluate=[&](const X&y){
        Val t=eval(p,y);++o.used;
        if(t.score<o.best.score){o.best=t;o.bx=y;}
        if(o.best.score<=.001&&o.hit==B+1)o.hit=o.used;
        if(o.used%interval==0||o.used==B)o.trace.push_back(o.best.score);
        return t;
    };
    for(int i=0;i<N;i++){x[i]=init(p,r);f[i]=evaluate(x[i]);}
    auto search=[&](int i){
        int k=r.i(N-1);if(k>=i)k++;int j=r.i(d);X y=x[i];
        y[j]+=(2*r.u()-1)*(x[i][j]-x[k][j]);auto [l,u]=bounds(p,j);y[j]=clamp(y[j],l,u);
        Val a=evaluate(y);if(a.score<f[i].score){x[i]=y;f[i]=a;trial[i]=0;}else trial[i]++;
    };
    while(o.used<B){
        for(int i=0;i<N&&o.used<B;i++)search(i);
        array<double,N> cum{};double sum=0;
        for(int i=0;i<N;i++){sum+=1/(1+f[i].score);cum[i]=sum;}
        for(int b=0;b<N&&o.used<B;b++){int i=upper_bound(cum.begin(),cum.end(),r.u()*sum)-cum.begin();search(min(i,N-1));}
        if(o.used<B){
            // Freeze probabilities after onlookers; consider every source in index order.
            // Several scouts may be triggered; all replacements consume one evaluation.
            auto prob=abandonment_probabilities(x,trial,d);
            for(int i=0;i<N&&o.used<B;i++)if(r.u()<prob[i]){x[i]=init(p,r);f[i]=evaluate(x[i]);trial[i]=0;o.scouts++;}
        }
        o.cycles++;
    }
    o.ms=chrono::duration<double,milli>(chrono::steady_clock::now()-start).count();return o;
}
int main(int argc,char**argv){
    int B=argc>1?stoi(argv[1]):40000,R=argc>2?stoi(argv[2]):30;
    string out=argc>3?argv[3]:"supplemental/results";if(B<100||B%100||B>40000||R<1)return 2;
    if(argc>4&&string(argv[4])=="test"){
        array<X,N>x{};array<int,N>tr{};auto p=abandonment_probabilities(x,tr,1);for(double v:p)if(v!=0)return 3;
        tr[0]=1;p=abandonment_probabilities(x,tr,1);if(p[0]!=1||p[1]!=0)return 4;
        for(int j=0;j<N;j++) {x[j][0]=j;tr[j]=j+1;}p=abandonment_probabilities(x,tr,1);
        for(double v:p)if(!isfinite(v)||v<0||v>1)return 5;
        for(int k=0;k<(int)P.size();k++){auto o=optimize_iap(k,100,1000);if(o.used!=1000||o.trace.size()!=100||!isfinite(o.best.score)||o.trace.back()!=o.best.score)return 6;for(int j=1;j<100;j++)if(o.trace[j]>o.trace[j-1])return 7;}
        cout<<"IAP probability guards and 30 budget/trace tests passed\n";return 0;
    }
    filesystem::create_directories(out);int total=P.size()*R;vector<Run> runs(total);
    #pragma omp parallel for schedule(dynamic)
    for(int k=0;k<total;k++)runs[k]=optimize_iap(k/R,100+k%R,B);
    ofstream a(out+"/iap_runs.csv"),b(out+"/iap_traces.csv");
    a<<"problem,algorithm,seed,evaluations,cycles,score,objective,violation,hit,scouts,wall_ms,x\n";
    b<<"problem,algorithm,seed";for(int j=1;j<=100;j++)b<<","<<j*B/100;b<<"\n";
    for(auto&o:runs){a<<setprecision(17)<<P[o.p].name<<",IAP-ABC,"<<o.seed<<","<<o.used<<","<<o.cycles<<","<<o.best.score<<","<<o.best.raw<<","<<o.best.viol<<","<<o.hit<<","<<o.scouts<<","<<o.ms<<",\"";for(int j=0;j<P[o.p].d;j++){if(j)a<<";";a<<o.bx[j];}a<<"\"\n";b<<setprecision(17)<<P[o.p].name<<",IAP-ABC,"<<o.seed;for(double v:o.trace)b<<","<<v;b<<"\n";}
    cout<<total<<" IAP runs completed\n";
}
