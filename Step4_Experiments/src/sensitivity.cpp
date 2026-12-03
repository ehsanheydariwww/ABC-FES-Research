#define main experiment_main
#include "experiment.cpp"
#undef main
int main(int argc,char**argv){
 string out=argc>1?argv[1]:"sal_sensitivity.csv"; int B=argc>2?stoi(argv[2]):40000,R=argc>3?stoi(argv[3]):30;
 const int windows[]={10,25,50}; const double deltas[]={.0001,.001,.01}; const int pp[]={10,29};
 vector<Run> runs(2*9*R);
 #pragma omp parallel for schedule(dynamic)
 for(int k=0;k<(int)runs.size();k++){int c=k/R; runs[k]=optimize(pp[c/9],1,100+k%R,B,windows[(c%9)/3],deltas[c%3]);}
 ofstream f(out); f<<"problem,W,delta,seed,evaluations,score,scouts,mean_limit\n";
 for(int k=0;k<(int)runs.size();k++){int c=k/R;auto&o=runs[k];f<<setprecision(17)<<P[o.p].name<<","<<windows[(c%9)/3]<<","<<deltas[c%3]<<","<<o.seed<<","<<o.used<<","<<o.best.score<<","<<o.scouts<<","<<o.mean_limit<<"\n";}
}
