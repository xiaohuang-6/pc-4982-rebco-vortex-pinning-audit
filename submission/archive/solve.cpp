#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int pc,sh; bool small;
thread_local mt19937_64 rng;
inline double un(){return generate_canonical<double,53>(rng);}
inline double gauss(){return normal_distribution<double>()(rng);}
inline double sq(double x){return x*x;}
template<typename V> string arr(const V& a) {
 ostringstream o;o<<setprecision(10)<<"[";int k=0;for(auto x:a)o<<(k++?",":"")<<x;o<<"]";return o.str();
}
string run(int);
#ifndef REPS
#define REPS 128
#endif
int main(int argc,char**argv){
 if(argc<4)return 1;
 pc=atoi(argv[1]);sh=atoi(argv[2]);small=argc>4;
 int nr=small?2:REPS;
 vector<string> rows(nr);
 string out=argv[3];int finished=0;
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<nr;i++){
  long long seed=pc*1000000000LL+sh*1000000+i;
  rng.seed(seed);
  string s=run(i);
  if(s.find(":nan")!=string::npos||s.find(":inf")!=string::npos) abort();
  #pragma omp critical
  {
   rows[i]="{\"seed\":"+to_string(seed)+","+s+"}";
   if(++finished==nr||finished%16==0){
    ofstream f(out+".tmp");f<<"{\"pc\":"<<pc<<",\"shard\":"<<sh<<",\"target\":"<<nr<<",\"replicas\":[";
    int k=0;for(auto& v:rows)if(v.size())f<<(k++?",":"")<<v;
    f<<"]}\n";f.close();if(!f||rename((out+".tmp").c_str(),out.c_str()))abort();
   }
  }
 }
}

string yielding(int idx){
 int L=small?12:48,n=L*L;
 double sigma=pc==1861?.41+.06*sh:0;
 double T=(pc==1906?sh:idx%4)*.006;
 double loading=pc==1906?pow(10.,-5+(idx%6)*.5):0;
 double age=.15*((idx/4)%4);
 vector<double> s(n,sigma),y(n),ds(n);
 for(int i=0;i<n;i++){s[i]+=.2*gauss();y[i]=.7+.6*un()+age;}
 double initial=accumulate(s.begin(),s.end(),0.)/n;
 for(auto& v:s)v+=sigma-initial;
 ostringstream o;o<<setprecision(9)<<"\"L\":"<<L<<",\"stress0\":"<<sigma<<",\"thermal\":"<<T<<",\"rate\":"<<loading<<",\"age\":"<<age<<",\"trace\":[";
 int next=1,prev=0;vector<long> tries(42),fires(42);
 double eps=0,block=0;long ne=0,mechanical=0;vector<int> activity(L);
 for(int t=1;t<=(small?200:60000);t++){
  fill(ds.begin(),ds.end(),0.);
  double avg=0;
  for(int i=0;i<n;i++){
   double gap=y[i]-abs(s[i]);int k=clamp(int(floor(gap*40))+1,0,41);tries[k]++;
   if(gap>0&&(T==0||un()>=-expm1(-pow(gap,1.5)/T)))continue;
   ++fires[k];++ne;mechanical+=gap<=0;
   ++activity[i/L];double drop=.8*s[i];avg+=drop/n;ds[i]-=drop;y[i]=.7+.6*un();
   int x=i%L,z=i/L;
   for(int j=-3;j<=3;j++)for(int l=-3;l<=3;l++)if(j||l){
    double w=.08*cos(4*atan2(l,j))/(j*j+l*l);
    ds[(x+j+L)%L+L*((z+l+L)%L)]+=drop*w;
    ds[i]-=drop*w;
   }
  }
  eps+=avg;block+=avg;
  for(int i=0;i<n;i++)s[i]+=ds[i]+(pc==1861?avg:loading);
  if(t==next){
   double mean=accumulate(s.begin(),s.end(),0.)/n;
   if(abs(mean-(pc==1861?sigma:t*loading-eps))>1.e-6) abort();
   o<<(t>1?",":"")<<"["<<t<<","<<mean<<","<<eps<<","<<block/(t-prev)<<","<<ne<<","<<mechanical<<","<<*max_element(activity.begin(),activity.end())<<"]";
   next=1+int(1.12*t);prev=t;block=0;ne=mechanical=0;fill(activity.begin(),activity.end(),0);
  }
 }
 o<<"],\"samples\":"<<arr(tries)<<",\"events\":"<<arr(fires);return o.str();
}
string ferroelectric(int idx){
 int L=small?16:96,n=L*L,H=1+((idx/2)%4);
 double temp=.45+.15*sh,rate=pow(10.,-4+((idx/8)%3)*.5);
 bool seed=idx%2;
 vector<int>m(n*H,-1);vector<double>bias(n*H);int sum=-n*H;
 for(int i=0;i<n*H;i++){bias[i]=.1*gauss();if(seed&&i%L<L/8){m[i]=1;sum+=2;}}
 double coercive=-1;
 ostringstream o;o<<"\"L\":"<<L<<",\"layers\":"<<H<<",\"T\":"<<temp<<",\"rate\":"<<rate<<",\"seed_wall\":"<<seed<<",\"trace\":[";
 long isolated=0,growth=0;
 for(int t=0;t<(small?50:5./rate);t++){
  double E=t*rate;
  for(int j=0;j<n*H;j++){
   int i=rng()%(n*H),x=i%L,r=i/L%L;
   int a=m[i+(x==L-1?1-L:1)]+m[i+(x==0?L-1:-1)]+m[i+L*(r==L-1?1-L:1)]+m[i+L*(r==0?L-1:-1)];
   int z=i/n,q=(z>0)+(z+1<H);
   if(z>0)a+=m[i-n];if(z+1<H)a+=m[i+n];
   if(un()<1/(1+exp(2*m[i]*(a+E+bias[i])/temp))){
    m[i]*=-1;sum+=2*m[i];if(m[i]>0){if(a==-4-q)isolated++;else growth++;}
   }
  }
  if(coercive<0&&sum>=0)coercive=E;
  if(t%max(1,int(.01/rate))==0)o<<(t?",":"")<<"["<<E<<","<<double(sum)/(n*H)<<","<<isolated<<","<<growth<<"]";
 }
 if(sum!=accumulate(m.begin(),m.end(),0))abort();
 o<<"],\"coercive\":"<<coercive;return o.str();
}
string plastic(int idx){
 const int n=12;double rho[n],M[n],back[n]{};
 double mult=.6+.1*(idx%5),recovery=.8+.4*((idx/5)%4);if(pc==505)mult+=sh*.12;
 for(int j=0;j<n;j++){rho[j]=.02+.005*un();M[j]=.25+.25*un();}
 double x=0,e=0,ep=0,irr=0,damage=0,creep=0;
 double dose=pc==2628?.0003*sh:0;
 int hold=pc==2628?50*(idx%4):0;
 int cycles=pc==2628?(small?3:2000):1;
 ostringstream o;o<<"\"multiplication\":"<<mult<<",\"recovery\":"<<recovery<<",\"dose_rate\":"<<dose<<",\"hold\":"<<hold<<",\"history\":[";
 int k=0;double life=-1;
 for(int c=0;c<cycles;c++){
  double peak=0,lo=0,diss=0;int st=pc==2628?400+hold:2000;
  for(int j=0;j<st;j++){
   double strain=pc==2628?(.01*(j<100?j*.01:j<100+hold?1:j<300+hold?1-(j-100-hold)*.01:-1+(j-300-hold)*.01)):.25*j/st;
   double sigma=80*(strain-ep);peak=max(peak,sigma);lo=min(lo,sigma);
   double total=accumulate(rho,rho+n,0.),dep=0;double dt=.005;
   for(int a=0;a<n;a++){
    double forest=total-.8*rho[a],Y=.06+.19*sqrt(forest)+.08*sqrt(irr),tau=sigma*M[a]-back[a];
    double dg=dt*copysign(pow(min(1.5,abs(tau)/Y),8)*.002,tau);
    dep+=M[a]*dg;
    rho[a]=max(1e-8,rho[a]+abs(dg)*(mult*sqrt(forest)-(pc==2628?10:1)*recovery*rho[a])+dose*dt*.01);
    back[a]+=.8*dg-3*abs(dg)*back[a];
   }
   double dc=pc==2628?dt*(1e-5*pow(sigma,3)+dose*.1*sigma):0;
   ep+=dep+dc;creep+=abs(dc);irr+=dt*dose;diss+=abs(dep*sigma);
   damage+=.25*abs(dep*sigma)+.6*abs(dc)+irr*dt*5.e-5;
   if(damage>=1&&life<0)life=c+1;
   if(pc==505&&j%10==0)o<<(k++?",":"")<<"["<<strain<<","<<ep<<","<<sigma<<","<<total<<"]";
  }
  if(pc==2628&&(c<10||c%10==0))o<<(k++?",":"")<<"["<<c<<","<<peak<<","<<lo<<","<<irr<<","<<diss<<","<<creep<<","<<damage<<"]";
 }
 o<<"],\"first_unit_damage\":"<<life;return o.str();
}
string vortex(int idx){
 int n=small?16:100,L=int(sqrt(n));
 int centers=2*n+sh*n;
 vector<double>x(n),y(n),u(centers),v(centers),fx(n),fy(n);
 for(int i=0;i<n;i++){x[i]=i%L+.03*gauss();y[i]=i/L+.03*gauss();}
 mt19937_64 base(498200+idx);
 for(int i=0;i<centers;i++){u[i]=generate_canonical<double,53>(base)*L;v[i]=generate_canonical<double,53>(base)*L;}
 double A=.15+.04*(idx%5);double crit=-1;ostringstream o;o<<"\"small_density\":"<<sh<<",\"small_strength\":"<<A<<",\"transport\":[";
 auto wrap=[&](double z){return z-L*nearbyint(z/L);};
 for(int j=0;j<(small?5:40);j++){
  double drive=j*.02,avg=0;int steps=small?20:1000;
  for(int k=0;k<steps;k++){
   for(int i=0;i<n;i++){
    fx[i]=drive-.08*sin(4*M_PI*x[i]/L);fy[i]=0;
    for(int t=0;t<n;t++)if(t!=i){
     double dx=wrap(x[i]-x[t]),dy=wrap(y[i]-y[t]),r2=dx*dx+dy*dy;
     if(r2>9)continue;double w=exp(-sqrt(r2))/(r2+.001);fx[i]+=dx*w;fy[i]+=dy*w;
    }
    for(int t=0;t<centers;t++){
     double dx=wrap(x[i]-u[t]),dy=wrap(y[i]-v[t]),r2=dx*dx+dy*dy;
     double r=t<2*n?.19:.08;if(r2>9*r*r)continue;
     double w=(t<2*n?.25:A)*exp(-.5*r2/(r*r))/r;fx[i]-=dx*w;fy[i]-=dy*w;
    }
   }
   for(int i=0;i<n;i++){x[i]+=.03*fx[i];y[i]+=.03*fy[i];if(k>=steps/2)avg+=2.*fx[i]/(steps*n);}
  }
  if(crit<0&&avg>.01)crit=drive;
  o<<(j?",":"")<<"["<<drive<<","<<avg<<"]";
 }
 o<<"],\"onset\":"<<crit;return o.str();
}
string run(int idx){
 if(pc==1861||pc==1906)return yielding(idx);
 if(pc==2639)return ferroelectric(idx);
 if(pc==4982)return vortex(idx);
 return plastic(idx);
}
