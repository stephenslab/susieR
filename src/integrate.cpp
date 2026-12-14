// Adaptive integration of a binomial likelihood over Gaussian random effects.
// All nodes use standard-normal conventions. No matrices with p x p entries.
#include <cpp11.hpp>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>
#include <numeric>
using namespace cpp11;
using namespace cpp11::literals;
using std::vector;
namespace {
inline double sigmoid(double x) {
  if (x<0.) { double e=std::exp(x); return e/(1+e); }
  return 1/(1+std::exp(-x));
}
inline double soft(double x) {return std::max(x,0.)+std::log1p(std::exp(-std::abs(x)));}
struct Term {double ll, g, w, mean, var, ep;};
// Tilt a standard normal by the binomial likelihood. Center the quadrature
// at the conditional mode and rescale by its inverse square-root curvature.
Term term(double y,double m,double eta,double tau,const doubles& nodes,
          const doubles& weights){
  if(tau==0.) {
    double p=sigmoid(eta);
    return {y*eta-m*soft(eta),y-m*p,m*p*(1-p),eta,0.,p};
  }
  double delta=0., lo=-tau*(m-y), hi=tau*y;
  for(int j=0;j<70;++j) {
    double p=sigmoid(eta+delta);
    double score=tau*(y-m*p)-delta;
    double step=score/(1+tau*m*p*(1-p));
    if(std::abs(step) < 1e-11*(1+std::abs(delta))) break;
    if(score>0) lo=delta; else hi=delta;
    double cand=delta+step;
    delta=(cand>lo && cand<hi)?cand:0.5*(lo+hi);
  }
  double mode=eta+delta,pm=sigmoid(mode);
  double h=1./std::sqrt(1+tau*m*pm*(1-pm)),sd=h*std::sqrt(tau);
  double base=y*mode-m*soft(mode)-.5*delta*delta/tau;
  double a=0.,b=0.,b2=0.,g=0.,g2=0.,w=0.,ep=0.;
  for(int k=0;k<nodes.size();++k) {
    double z=nodes[k],diff=sd*z, u=mode+diff,p=sigmoid(u);
    double val=y*u-m*soft(u)-.5*(delta+diff)*(delta+diff)/tau;
    double prob=weights[k]*std::exp(val-base+.5*z*z);
    double r=y-m*p;
    a+=prob; b+=prob*diff; b2+=prob*diff*diff;
    g+=prob*r; g2+=prob*r*r; w+=prob*m*p*(1-p);ep+=prob*p;
  }
  if(!(a>0.) || !std::isfinite(a)) stop("Unstable marginal quadrature");
  b/=a; double v=std::max(0.,b2/a-b*b);
  g/=a;
  // Two equivalent identities. Use whichever avoids cancellation.
  double info=w/a-(g2/a-g*g);
  if(tau*m*pm*(1.-pm)>1.) {
    g=(delta+b)/tau;
    info=(1.-v/tau)/tau;
  }
  return {base+std::log(h*a),g,std::max(0.,info),mode+b,v,ep/a};
}
// Safeguarded maximization on a bracket, including an interior starting point.
template<class F> double refine(F fn,double lo,double x,double hi,double tol){
  double a=x,b=x,fx=fn(x),fa=fx,fb=fx,d=0,e=0;
  for(int it=0;it<55;++it) {
    double mid=(lo+hi)/2.,t=tol*(1.+std::abs(x));
    if(std::abs(x-mid)<=2*t-(hi-lo)/2.) break;
    bool parab=false;
    if(std::abs(e)>t) {
      double r=(x-a)*(fx-fb),q=(x-b)*(fx-fa),p=(x-b)*q-(x-a)*r;
      q=2*(q-r);
      if(q>0) p=-p; else q=-q;
      double old=e;e=d;
      if(std::abs(p)<std::abs(.5*q*old)&&p>q*(lo-x)&&p<q*(hi-x)){
        d=p/q;parab=true;
        if(x+d-lo<2*t || hi-x-d<2*t) d=(x<mid)?t:-t;
      }
    }
    if(!parab){e=(x<mid)?hi-x:lo-x;d=.3819660112501051*e;}
    double u=x+(std::abs(d)>=t?d:std::copysign(t,d)),fu=fn(u);
    if(fu>=fx){
      if(u>x) lo=x;else hi=x;
      b=a;fb=fa;a=x;fa=fx;x=u;fx=fu;
    }else{
      if(u<x) lo=u;else hi=u;
      if(fu>=fa || a==x){b=a;fb=fa;a=u;fa=fu;}
      else if(fu>=fb || b==x || b==a){b=u;fb=fu;}
    }
  }
  return x;
}
template<class F> double grid_opt(F fn,vector<double> grid,double tol){
  std::sort(grid.begin(),grid.end());
  grid.erase(std::unique(grid.begin(),grid.end()),grid.end());
  int m=grid.size();vector<double> vals(m); int best=0;
  for(int j=0;j<m;++j) {vals[j]=fn(grid[j]); if(vals[j]>vals[best])best=j;}
  double x=grid[best],v=vals[best];
  for(int j=0;j<m;++j){
    if((j>0 && vals[j]<vals[j-1])||(j<m-1 && vals[j]<vals[j+1]))continue;
    if(j>0 && j<m-1 && vals[j]==vals[j+1] && vals[j]==vals[j-1]) continue;
    double lo=grid[std::max(0,j-1)], hi=grid[std::min(j+1,m-1)];
    if(hi<=lo)continue;
    double q=refine(fn,lo,grid[j],hi,tol),w=fn(q);
    if(w>v+1e-10){v=w;x=q;}
  }
  return x;
}
}

[[cpp11::register]]
writable::list marginal_cpp(const doubles& y,const doubles& m,const doubles& eta,double tau,
                  const doubles& nodes,const doubles& weights) {
  int n=y.size();
  if(n!=m.size()||n!=eta.size()||nodes.size()!=weights.size())stop("Dimension mismatch");
  writable::doubles ll(n),g(n),w(n),mean(n),v(n),ep(n);
  for(int i=0;i<n;++i){
    Term a=term(y[i],m[i],eta[i],tau,nodes,weights);
    ll[i]=a.ll+Rf_lchoose(m[i],y[i]);g[i]=a.g;w[i]=a.w;
    mean[i]=a.mean;v[i]=a.var;ep[i]=a.ep;
  }
  return writable::list({"loglik"_nm=ll,"score"_nm=g,"information"_nm=w,
    "latent_mean"_nm=mean,"latent_variance"_nm=v,"posterior_probability"_nm=ep});
}

// Second-order genetic uncertainty adjustment for the dispersion profile.
[[cpp11::register]]
double profile_cpp(const doubles& y,const doubles& m,const doubles& eta,const doubles& v,
                  double tau,double lower,double upper,const doubles& nodes,const doubles& weights){
  int n=y.size();
  if(n!=m.size()||n!=eta.size()||n!=v.size()||nodes.size()!=weights.size())stop("Dimension mismatch");
  if(lower==upper)return lower;
  auto f=[&](double t){
    double value=0.;
    for(int i=0;i<n;++i){
      Term a=term(y[i],m[i],eta[i],t,nodes,weights);
      value+=a.ll-.5*a.w*v[i];
    }
    return value;
  };
  vector<double> grid={lower,tau,upper};
  for(double t=.0005; t<upper; t*=5) if(t>lower)grid.push_back(t);
  return grid_opt(f,grid,1e-6);
}

// Exact Gaussian single-effect updates for the local observed-data quadratic.
// The location of the expansion need not be the current fitted value.
[[cpp11::register]]
writable::list sweep_cpp(const doubles_matrix<>& X, const doubles& eta, const doubles& g, const doubles& w,
               double intercept, const doubles_matrix<>& oldfit, const doubles& V,
               const doubles& pi, bool estimate, bool fit_intercept, double null_threshold){
  int n=X.nrow(),p=X.ncol(),L=V.size();
  if(n!=eta.size() || n!=g.size() || n!=w.size() || p!=pi.size() ||
     n!=oldfit.nrow() || L!=oldfit.ncol() || p<1)stop("Dimension mismatch");
  writable::doubles_matrix<> alpha(p,L),mu(p,L),mu2(p,L),lbf_var(p,L),pred(n,L);
  writable::doubles updates(L), lbf(L),kl(L),var(n),fitted(n);
  // Skipped null slots and accumulated quantities require explicit zeroes.
  // cpp11's output storage is not guaranteed to be zero-initialized.
  std::fill_n(REAL(mu.data()), mu.size(), 0.);
  std::fill_n(REAL(mu2.data()), mu2.size(), 0.);
  std::fill_n(REAL(lbf_var.data()), lbf_var.size(), 0.);
  std::fill_n(REAL(lbf.data()), L, 0.);
  std::fill_n(REAL(kl.data()), L, 0.);
  std::fill_n(REAL(var.data()), n, 0.);
  double* predicted = REAL(pred.data());
  std::fill_n(predicted, pred.size(), 0.);
  const double* design = REAL(X.data());
  vector<double> r(n),D(p),score(p),logprior(p),tmp(p),resid(n);
  double sw=0,avg=0;
  for(int i=0;i<n;++i){
    sw+=w[i];fitted[i]=intercept;
    for(int l=0;l<L;++l)fitted[i]+=oldfit(i,l);
    resid[i]=g[i]+w[i]*(eta[i]-fitted[i]);
  }
  if(sw<1e-12)stop("No observed information for the genetic update");
  auto center=[&](){
    if(!fit_intercept)return;
    double da=std::accumulate(resid.begin(),resid.end(),0.)/sw;
    da=std::max(-3.,std::min(3.,da));
    intercept+=da;
    for(int i=0;i<n;++i){resid[i]-=w[i]*da;fitted[i]+=da;}
  };
  center();
  for(int j=0;j<p;++j){
    const double* x=design+static_cast<R_xlen_t>(n)*j;
    double d=0.;
    for(int i=0;i<n;++i)d+=w[i]*x[i]*x[i];
    D[j]=d;avg+=d*pi[j];logprior[j]=std::log(pi[j]);
  }
  if(avg<=0.)stop("All predictors have zero weighted variance");
  bool unchanged_null=false;
  for(int l=0;l<L;++l){
    bool was_null=true;
    for(int i=0;i<n;++i){
      was_null=was_null && oldfit(i,l)==0.;
      r[i]=resid[i]+w[i]*oldfit(i,l);
    }
    if(estimate && unchanged_null && was_null && V[l]==0.){
      for(int j=0;j<p;++j)alpha(j,l)=pi[j];
      updates[l]=0.;continue;
    }
    double top=0.;
    for(int j=0;j<p;++j){
      const double* x=design+static_cast<R_xlen_t>(n)*j;double u=0;
      for(int i=0;i<n;++i)u+=r[i]*x[i];
      score[j]=u;
      if(pi[j]>0. && D[j]>0.)top=std::max(top,u*u/D[j]);
    }
    auto logbf=[&](double v){
      if(v==0.)return 0.;
      double hi=R_NegInf;
      for(int j=0;j<p;++j) {
        double q=D[j]*v;
        tmp[j]=logprior[j]+.5*(score[j]*score[j]*(v/(1.+q))-std::log1p(q));
        hi=std::max(hi,tmp[j]);
      }
      double sum=0.;
      for(int j=0;j<p;++j) sum+=std::exp(tmp[j]-hi);
      return hi+std::log(sum);
    };
    double v=V[l];
    if(estimate){
      v=0.;
      if(top>1.){
        auto objective=[&](double u){return logbf(std::expm1(u)/avg);};
        vector<double> grid={0.,.025,.1,.3,.7,1.,1.5,2.,2.75,3.5,4.5,5.5};
        double right=std::max({7.,std::log1p(top)+3.,std::log1p(V[l]*avg)});
        for(double q=6.5;q<right;q+=1.2)grid.push_back(q);
        grid.push_back(right);
        double u=grid_opt(objective,grid,1e-5);
        v=std::expm1(u)/avg;
        if(logbf(V[l])>logbf(v)+1e-10) v=V[l];
        if(logbf(v)<=null_threshold+1e-9)v=0.;
      }
    }
    updates[l]=v; lbf[l]=logbf(v);
    unchanged_null=was_null && v==0.;
    vector<double> slot2(n,0.);
    for(int j=0;j<p;++j){
      double q=D[j]*v, vv=v/(1.+q), b=vv*score[j];
      double logb=.5*(score[j]*b-std::log1p(q));
      double a=pi[j]==0.?0.:std::exp(logprior[j]+logb-lbf[l]);
      lbf_var(j,l)=logb;alpha(j,l)=a;mu(j,l)=b;mu2(j,l)=vv+b*b;
      if(a==0. || v==0.)continue;
      kl[l]+=a*(logb-lbf[l]+.5*(std::log1p(q)+(vv+b*b)/v-1.));
      const double* x=design+static_cast<R_xlen_t>(n)*j;double m1=a*b,m2=a*(vv+b*b);
      double* dest=predicted+static_cast<R_xlen_t>(n)*l;
      for(int i=0;i<n;++i){dest[i]+=m1*x[i];slot2[i]+=m2*x[i]*x[i];}
    }
    for(int i=0;i<n;++i){
      double diff=pred(i,l)-oldfit(i,l);
      fitted[i]+=diff;resid[i]-=w[i]*diff;
      var[i]+=std::max(0.,slot2[i]-pred(i,l)*pred(i,l));
    }
  }
  center();
  return writable::list({"intercept"_nm=as_sexp(intercept),"eta"_nm=fitted,"var"_nm=var,
    "alpha"_nm=alpha,"mu"_nm=mu,"mu2"_nm=mu2,"V"_nm=updates,"pred"_nm=pred,
    "lbf"_nm=lbf,"lbf_variable"_nm=lbf_var,"KL"_nm=kl});
}
