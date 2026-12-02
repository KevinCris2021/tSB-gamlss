// Experimental transformed quadrature for SB, tSB and tSB0 (v4).
// V4 retains V3 moments/information and adds CDF and quantiles.
// Preserves the v2 moments API; adds a vectorized expected-information API.
// Public functions have new names: no replacement of the v0.1.0 API.
// Parameters: mu, phi, tau=1/(1+nu); derivatives in (eta, alpha, tau).
// Quadrature nodes and weights must correspond to (0,1).
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace tsb_v2 {

struct Node { double u, D, log_weight; };
struct Derivatives { double A, DD, Dt, t, tt; };
struct Cderiv { double first, second; };
struct Term {
  double lw, l1w, base;
  std::array<double,3> s;
  std::array<double,6> h; // etaeta, etaalpha, etatau, alphaalpha, alphatau, tautau
};
struct Result {
  double log_prob;
  std::array<double,3> score;
  std::array<double,9> H; // column-major 3 x 3
};

inline double logadd(double a, double b) {
  const double mx = std::max(a,b);
  return mx + std::log1p(std::exp(std::min(a,b)-mx));
}
inline double softplus(double x) {
  return std::max(x,0.0) + std::log1p(std::exp(-std::abs(x)));
}

// Bernoulli-polynomial expansion of the log-gamma ratio.
inline Cderiv C_derivatives(double tau) {
  if (tau <= 0.02) {
    const double c[] = {3./8.,-1./8.,3./64.,-1./64.,3./640.,-1./384.,33./14336.,-1./2048.};
    double d1=8*c[7], d2=8*7*c[7];
    for (int k=7;k>=1;--k) d1=d1*tau+k*c[k-1];
    for (int k=7;k>=2;--k) d2=d2*tau+k*(k-1)*c[k-1];
    return {d1,d2};
  }
  const double z=1/tau;
  const double dg=R::digamma(z+1.5)-R::digamma(z+1);
  const double tg=R::trigamma(z+1.5)-R::trigamma(z+1);
  return {-dg*z*z+0.5*z, 2*dg*z*z*z+tg*z*z*z*z-0.5*z*z};
}

inline double P_series(double q,int j) {
  double p=1.0/(20+j);
  for (int k=19;k>=0;--k) p=1.0/(k+j)+q*p;
  return p;
}

inline Derivatives F_derivatives(double D,double tau,const Cderiv& C) {
  const double den=2+tau*D, A=(1+1.5*tau)/den, B=D/den;
  const double q=tau*B;
  double Ft,Ftt;
  if (q<=0.125) {
    Ft=C.first+B*B*P_series(q,2)-1.5*B;
    Ftt=C.second-2*B*B*B*P_series(q,3)+1.5*B*B;
  } else {
    const double diff=std::log1p(tau*D/2)-q;
    Ft=C.first+diff/(tau*tau)-1.5*B;
    Ftt=C.second+(q*q-2*diff)/(tau*tau*tau)+1.5*B*B;
  }
  return {A,tau*A/den,(D-3)/(den*den),Ft,Ftt};
}

inline double log_density(double u,double tau) {
  const double scale=1/std::sqrt(1+tau);
  const double df=tau==0 ? std::numeric_limits<double>::infinity() : 2+2/tau;
  if (!std::isfinite(df)) return -0.5*u*u-0.91893853320467274178;
  return R::dt(u/scale,df,1)-std::log(scale);
}

// Prepare continuous components once per (mu, phi, tau).  Scores and
// Hessians are derivatives at fixed w, not derivatives of moving nodes.
std::vector<Term> prepare(double mu,double phi,double tau,
                          const std::vector<Node>& nodes,bool deriv,bool hessian) {
  const double a=mu*(1-mu), b=1-2*mu;
  const double logmu=std::log(mu), log1mu=std::log1p(-mu);
  const double eta=logmu-log1mu, logphi=std::log(phi);
  const double sc=std::exp(0.5*(logphi+logmu+log1mu));
  const Cderiv C=deriv ? C_derivatives(tau) : Cderiv{0,0};
  std::vector<Term> terms(nodes.size());
  for (std::size_t j=0;j<nodes.size();++j) {
    const Node& n=nodes[j];
    Term& t=terms[j];
    const double ellw=eta+2*std::asinh(n.u*sc/2);
    t.lw=-softplus(-ellw); t.l1w=-softplus(ellw);
    const double lf=std::log(2.0)+logmu+log1mu-logadd(t.lw+log1mu,logmu+t.l1w);
    t.base=n.log_weight+lf+log_density(n.u,tau);
    if (!deriv) continue;
    const double root=std::exp(0.5*(logphi+t.lw+t.l1w));
    const double r=n.u*root;
    const double re=-1-b*r, ree=2*a*r-b*re;
    const double De=2*n.u*re/root;
    const Derivatives F=F_derivatives(n.D,tau,C);
    t.s={{-F.A*De,-0.5+F.A*n.D,F.t}};
    if (!hessian) continue;
    const double Dee=2*(re*re+r*ree)/(root*root);
    t.h={{F.DD*De*De-F.A*Dee,
          -F.DD*De*n.D+F.A*De,
          F.Dt*De,
          F.DD*n.D*n.D-F.A*n.D,
          -F.Dt*n.D,F.tt}};
  }
  return terms;
}

// Evaluate one count using cached nodes.  The scratch vector is reused
// across the support.  The binomial coefficient cancels in the posterior.
Result evaluate(double y,double m,const std::vector<Term>& terms,
                std::vector<double>& scratch,bool deriv,bool hessian) {
  double mx=-std::numeric_limits<double>::infinity();
  for (std::size_t j=0;j<terms.size();++j) {
    const Term& t=terms[j];
    scratch[j]=t.base+y*t.lw+(m-y)*t.l1w;
    mx=std::max(mx,scratch[j]);
  }
  if (!std::isfinite(mx)) Rcpp::stop("Non-finite quadrature integrand.");
  double sum=0;
  for (double& q:scratch) { q=std::exp(q-mx); sum+=q; }
  Result out{};
  out.log_prob=R::lchoose(m,y)+mx+std::log(sum);
  if (!deriv) return out;
  for (std::size_t j=0;j<terms.size();++j) {
    const double p=scratch[j]/sum;
    if (p==0) continue;
    for (int k=0;k<3;++k) out.score[k]+=p*terms[j].s[k];
  }
  for (double s:out.score) if (!std::isfinite(s)) Rcpp::stop("Non-finite score.");
  if (!hessian) return out;
  const int row[]={0,0,0,1,1,2}, col[]={0,1,2,1,2,2};
  for (std::size_t j=0;j<terms.size();++j) {
    const double p=scratch[j]/sum;
    if (p==0) continue;
    const Term& t=terms[j];
    for (int k=0;k<6;++k) {
      const int i=row[k], l=col[k];
      out.H[i+3*l]+=p*(t.h[k]+(t.s[i]-out.score[i])*(t.s[l]-out.score[l]));
    }
  }
  for (int j=0;j<3;++j) for (int i=j+1;i<3;++i) out.H[i+3*j]=out.H[j+3*i];
  for (double h:out.H) if (!std::isfinite(h)) Rcpp::stop("Non-finite Hessian.");
  return out;
}

Result moments(double y,double m,double mu,double phi,double tau,
               const std::vector<Node>& nodes,bool deriv) {
  const std::vector<Term> terms=prepare(mu,phi,tau,nodes,deriv,deriv);
  std::vector<double> scratch(nodes.size());
  return evaluate(y,m,terms,scratch,deriv,deriv);
}

struct Information {
  double mass;
  std::array<double,3> mean_score;
  std::array<double,9> I_score,I_hessian;
};

// Exact finite sum over the support, with quadrature approximations to p and s.
// No renormalization or diagonal flooring: expose numerical/identifiability issues.
Information information(double m,double mu,double phi,double tau,
                        const std::vector<Node>& nodes,bool check_hessian) {
  const std::vector<Term> terms=prepare(mu,phi,tau,nodes,true,check_hessian);
  std::vector<double> scratch(nodes.size());
  long double mass=0;
  std::array<long double,3> ES{};
  std::array<long double,9> IS{},IH{};
  for (int y=0;;++y) {
    if (y%256==0) Rcpp::checkUserInterrupt();
    const Result res=evaluate(y,m,terms,scratch,true,check_hessian);
    const long double p=std::exp(static_cast<long double>(res.log_prob));
    mass+=p;
    for (int j=0;j<3;++j) {
      ES[j]+=p*res.score[j];
      for (int i=0;i<3;++i) {
        IS[i+3*j]+=p*res.score[i]*res.score[j];
        if (check_hessian) IH[i+3*j]-=p*res.H[i+3*j];
      }
    }
    if (y==static_cast<int>(m)) break;
  }
  Information out{};
  out.mass=static_cast<double>(mass);
  for (int j=0;j<3;++j) out.mean_score[j]=static_cast<double>(ES[j]);
  for (int k=0;k<9;++k) {
    out.I_score[k]=static_cast<double>(IS[k]);
    if (check_hessian) out.I_hessian[k]=static_cast<double>(IH[k]);
  }
  return out;
}

inline double at(const Rcpp::NumericVector& x,R_xlen_t i) { return x[x.size()==1?0:i]; }
std::vector<Node> make_rule(const Rcpp::NumericVector& nodes,
                            const Rcpp::NumericVector& weights) {
  const R_xlen_t K=nodes.size();
  if (K<1 || weights.size()!=K) Rcpp::stop("Invalid quadrature dimensions.");
  std::vector<Node> rule; rule.reserve(K);
  double total_weight=0;
  for (R_xlen_t j=0;j<K;++j) {
    const double x=nodes[j], wt=weights[j];
    if (!(x>0 && x<1 && wt>0 && std::isfinite(wt))) Rcpp::stop("Invalid quadrature node or weight.");
    const double v=2*x-1;
    // 1-v^2 = 4*x*(1-x), more stable near either endpoint.
    const double one_minus=4*x*(1-x), u=v/std::sqrt(one_minus);
    rule.push_back({u,u*u,std::log(2.0)+std::log(wt)-1.5*std::log(one_minus)});
    total_weight+=wt;
  }
  if (std::abs(total_weight-1)>1e-8) Rcpp::stop("Weights must integrate over (0,1).");
  return rule;
}
} // namespace tsb_v2

// Vectorized API: y fixes N; m, mu, phi and tau must have length 1 or N.
// Returns log_prob (N), score (N x 3), hessian (3 x 3 x N).
// SB: tau=0, tSB0: tau=1. The shape derivatives at either endpoint are lateral.
// [[Rcpp::export]]
Rcpp::List tsb_moments_v2_cpp(Rcpp::NumericVector y,Rcpp::NumericVector m,
    Rcpp::NumericVector mu,Rcpp::NumericVector phi,Rcpp::NumericVector tau,
    Rcpp::NumericVector nodes,Rcpp::NumericVector weights,bool derivatives=true) {
  using namespace tsb_v2;
  const R_xlen_t N=y.size(), K=nodes.size();
  if (N<1 || N>std::numeric_limits<int>::max() || K<1 || weights.size()!=K)
    Rcpp::stop("Invalid response or quadrature dimensions.");
  for (R_xlen_t size:{m.size(),mu.size(),phi.size(),tau.size()})
    if (size!=1 && size!=N) Rcpp::stop("Parameter lengths must be 1 or length(y).");
  const std::vector<Node> rule=make_rule(nodes,weights);
  Rcpp::NumericVector lp(N);
  Rcpp::NumericMatrix S(derivatives?N:0,3);
  Rcpp::NumericVector H(derivatives?9*N:0);
  for (R_xlen_t i=0;i<N;++i) {
    if (i%64==0) Rcpp::checkUserInterrupt();
    const double yi=y[i], mi=at(m,i), mui=at(mu,i), phii=at(phi,i), ti=at(tau,i);
    if (!(std::isfinite(mi) && mi>=0 && std::floor(mi)==mi && yi>=0 && yi<=mi && std::floor(yi)==yi &&
          mui>0 && mui<1 && phii>0 && std::isfinite(phii) && ti>=0 && ti<=1))
      Rcpp::stop("Invalid count or parameter at observation %d",static_cast<int>(i+1));
    const Result res=moments(yi,mi,mui,phii,ti,rule,derivatives);
    lp[i]=res.log_prob;
    if (derivatives) {
      for (int j=0;j<3;++j) S(i,j)=res.score[j];
      for (int j=0;j<9;++j) H[9*i+j]=res.H[j];
    }
  }
  if (!derivatives) return Rcpp::List::create(Rcpp::Named("log_prob")=lp);
  const Rcpp::CharacterVector nm=Rcpp::CharacterVector::create("eta","alpha","tau");
  Rcpp::colnames(S)=nm;
  H.attr("dim")=Rcpp::IntegerVector::create(3,3,static_cast<int>(N));
  H.attr("dimnames")=Rcpp::List::create(nm,nm,R_NilValue);
  return Rcpp::List::create(Rcpp::Named("log_prob")=lp,Rcpp::Named("score")=S,Rcpp::Named("hessian")=H);
}

// Vectorized expected information in (eta, alpha, tau).
// m, mu, phi and tau must each have length 1 or N (maximum length).
// check_hessian=false avoids computing conditional Hessians (Fisher scoring).
// [[Rcpp::export]]
Rcpp::List tsb_information_v2_cpp(Rcpp::NumericVector m,Rcpp::NumericVector mu,
    Rcpp::NumericVector phi,Rcpp::NumericVector tau,
    Rcpp::NumericVector nodes,Rcpp::NumericVector weights,bool check_hessian=true) {
  using namespace tsb_v2;
  const R_xlen_t N=std::max({m.size(),mu.size(),phi.size(),tau.size()});
  if (N<1 || N>std::numeric_limits<int>::max()) Rcpp::stop("Invalid parameter dimensions.");
  for (R_xlen_t size:{m.size(),mu.size(),phi.size(),tau.size()})
    if (size!=1 && size!=N) Rcpp::stop("Parameter lengths must be 1 or N.");
  const std::vector<Node> rule=make_rule(nodes,weights);
  Rcpp::NumericVector mass(N), IS(9*N), IH(check_hessian?9*N:0);
  Rcpp::NumericMatrix ES(N,3);
  for (R_xlen_t i=0;i<N;++i) {
    const double mi=at(m,i), mui=at(mu,i), phii=at(phi,i), ti=at(tau,i);
    if (!(std::isfinite(mi) && mi>=0 && mi<=std::numeric_limits<int>::max() &&
          std::floor(mi)==mi && mui>0 && mui<1 && phii>0 && std::isfinite(phii) && ti>=0 && ti<=1))
      Rcpp::stop("Invalid count or parameter at observation %d",static_cast<int>(i+1));
    const Information res=information(mi,mui,phii,ti,rule,check_hessian);
    mass[i]=res.mass;
    for (int j=0;j<3;++j) ES(i,j)=res.mean_score[j];
    for (int j=0;j<9;++j) {
      IS[9*i+j]=res.I_score[j];
      if (check_hessian) IH[9*i+j]=res.I_hessian[j];
    }
  }
  const Rcpp::CharacterVector nm=Rcpp::CharacterVector::create("eta","alpha","tau");
  Rcpp::colnames(ES)=nm;
  IS.attr("dim")=Rcpp::IntegerVector::create(3,3,static_cast<int>(N));
  IS.attr("dimnames")=Rcpp::List::create(nm,nm,R_NilValue);
  Rcpp::List out=Rcpp::List::create(Rcpp::Named("mass")=mass,
      Rcpp::Named("mean_score")=ES,Rcpp::Named("information")=IS);
  if (check_hessian) {
    IH.attr("dim")=Rcpp::IntegerVector::create(3,3,static_cast<int>(N));
    IH.attr("dimnames")=Rcpp::List::create(nm,nm,R_NilValue);
    out["information_hessian"]=IH;
  }
  return out;
}

// V4: cumulative probabilities and discrete quantiles, reusing V3 quadrature.
namespace tsb_v2 {
// Lower-tail binomial sum, anchored at the boundary count k.
// Used for extreme tails; retaining log(p) avoids premature underflow.
// Ratios descend from P(X=k) to P(X=0). No probability-scale tail
// or subtraction from one is needed.
inline double binom_lower_log_sum(double k, double m, double lp, double l1p,
                                  double anchor) {
  double logterm=0., logsum=0.;
  for (double j=k; j>0; --j) {
    const double lr=std::log(j)-std::log(m-j+1)+l1p-lp;
    logterm+=lr;
    logsum=logadd(logsum,logterm);
    // Successive ratios decrease. Bound all remaining terms by a
    // geometric series; stop only below double-precision relative error.
    if (lr<0.) {
      const double bound=logterm+lr-std::log(-std::expm1(lr));
      if (bound-logsum < -37.) break;
    }
  }
  return std::min(0.,anchor+logsum);
}

// For very small tails, avoid the known pbeta underflow path in Rmath.
// A boundary log-PMF below -500 on the small-tail side triggers the
// log-space sum. Also handle the complementary (large) tail explicitly.
inline double binom_tail_log(double q,double m,const Term& t,bool lower,
                             double lc_lo,double lc_hi) {
  const double k_hi=m-q-1;
  const double a_lo=lc_lo+q*t.lw+(m-q)*t.l1w;
  const double a_hi=lc_hi+k_hi*t.l1w+(m-k_hi)*t.lw;
  const bool small_lo=(q==0 || std::log(q)-std::log(m)<t.lw);
  const bool small_hi=(k_hi==0 || std::log(k_hi)-std::log(m)<t.l1w);
  if (small_lo && a_lo < -500.) {
    const double z=binom_lower_log_sum(q,m,t.lw,t.l1w,a_lo);
    return lower?z:std::log1p(-std::exp(z));
  }
  if (small_hi && a_hi < -500.) {
    const double z=binom_lower_log_sum(k_hi,m,t.l1w,t.lw,a_hi);
    return lower?std::log1p(-std::exp(z)):z;
  }
  // The endpoint masses are exact without calling pbeta.
  if (q==0 && lower) return a_lo;
  if (k_hi==0 && !lower) return a_hi;
  const bool reflect=t.lw>t.l1w;
  const double p=std::exp(reflect?t.l1w:t.lw);
  const double ans=R::pbinom(reflect?m-q-1:q,m,p,reflect?!lower:lower,1);
  // A finite interior tail must have finite log-probability. Recover it
  // from the binomial masses if Rmath returns an underflow or NaN.
  if (!std::isfinite(ans))
    return lower?binom_lower_log_sum(q,m,t.lw,t.l1w,a_lo):
                 binom_lower_log_sum(k_hi,m,t.l1w,t.lw,a_hi);
  return ans;
}

// Evaluate each tail directly. For w > 1/2, reflect the binomial count
// so the probability passed to R::pbinom does not round prematurely to 1.
double log_cdf(double q, double m, const std::vector<Term>& terms, bool lower) {
  const double neginf=-std::numeric_limits<double>::infinity();
  if(q<0) return lower?neginf:0.;
  if(q>=m) return lower?0.:neginf;
  q=std::floor(q);
  const double lc_lo=R::lchoose(m,q), lc_hi=R::lchoose(m,m-q-1);
  double mx=neginf, sum=0.;
  for(const Term& t:terms) {
    const double tail=binom_tail_log(q,m,t,lower,lc_lo,lc_hi);
    const double z=t.base+tail;
    if(z==neginf) continue;
    if(!std::isfinite(z)) Rcpp::stop("Non-finite CDF integrand.");
    if(z>mx) { sum=std::isfinite(mx)?sum*std::exp(mx-z)+1.:1.; mx=z; }
    else sum+=std::exp(z-mx);
  }
  if(sum==0.) return neginf;
  // Clip only roundoff above 1; do not renormalize quadrature weights.
  const double ans=mx+std::log(sum);
  if(ans>1e-7) Rcpp::stop("CDF exceeds one; check quadrature accuracy.");
  return std::min(0.,ans);
}
inline double log_complement(double lp) {
  return lp < -0.6931471805599453094 ? std::log1p(-std::exp(lp)) : std::log(-std::expm1(lp));
}
void check_distribution_args(double m,double mu,double phi,double tau) {
  if(!(std::isfinite(m)&&m>=0&&m<=std::numeric_limits<int>::max()&&std::floor(m)==m&&
       mu>0&&mu<1&&phi>0&&std::isfinite(phi)&&tau>=0&&tau<=1))
    Rcpp::stop("Invalid size or distribution parameters.");
}
}

// [[Rcpp::export]]
Rcpp::NumericVector tsb_cdf_v4_cpp(Rcpp::NumericVector q,Rcpp::NumericVector m,
    Rcpp::NumericVector mu,Rcpp::NumericVector phi,Rcpp::NumericVector tau,
    Rcpp::NumericVector nodes,Rcpp::NumericVector weights,bool lower_tail=true,bool log_p=false) {
  using namespace tsb_v2;
  const R_xlen_t N=q.size();
  for(R_xlen_t size:{m.size(),mu.size(),phi.size(),tau.size()})
    if(size!=1&&size!=N) Rcpp::stop("Parameter lengths must be 1 or length(q).");
  const auto rule=make_rule(nodes,weights);
  Rcpp::NumericVector out(N);
  // Cache the preceding preparation, useful when evaluating a whole support.
  double lm=NA_REAL, lp=NA_REAL, lt=NA_REAL;
  std::vector<Term> terms;
  for(R_xlen_t i=0;i<N;++i) {
    if(i%64==0) Rcpp::checkUserInterrupt();
    const double mi=at(m,i), mui=at(mu,i), phii=at(phi,i), ti=at(tau,i);
    check_distribution_args(mi,mui,phii,ti);
    if(std::isnan(q[i])) {out[i]=q[i];continue;}
    if(terms.empty()||mui!=lm||phii!=lp||ti!=lt) {
      terms=prepare(mui,phii,ti,rule,false,false);lm=mui;lp=phii;lt=ti;
    }
    const double ans=log_cdf(q[i],mi,terms,lower_tail);
    out[i]=log_p?ans:std::exp(ans);
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector tsb_quantile_v4_cpp(Rcpp::NumericVector p,Rcpp::NumericVector m,
    Rcpp::NumericVector mu,Rcpp::NumericVector phi,Rcpp::NumericVector tau,
    Rcpp::NumericVector nodes,Rcpp::NumericVector weights,bool lower_tail=true,bool log_p=false) {
  using namespace tsb_v2;
  const R_xlen_t N=p.size();
  for(R_xlen_t size:{m.size(),mu.size(),phi.size(),tau.size()})
    if(size!=1&&size!=N) Rcpp::stop("Parameter lengths must be 1 or length(p).");
  const auto rule=make_rule(nodes,weights);
  Rcpp::NumericVector out(N);
  double lm=NA_REAL, lp=NA_REAL, lt=NA_REAL;
  std::vector<Term> terms;
  for(R_xlen_t i=0;i<N;++i) {
    if(i%64==0) Rcpp::checkUserInterrupt();
    const double mi=at(m,i), mui=at(mu,i), phii=at(phi,i), ti=at(tau,i), pi=p[i];
    check_distribution_args(mi,mui,phii,ti);
    if(std::isnan(pi)) {out[i]=pi;continue;}
    if((log_p&&pi>0)||(!log_p&&(pi<0||pi>1))) Rcpp::stop("Invalid probability.");
    const double lprob=log_p?pi:std::log(pi);
    if(mi==0|| (lower_tail?lprob==-std::numeric_limits<double>::infinity():lprob==0)) {out[i]=0;continue;}
    if(lower_tail?lprob==0:lprob==-std::numeric_limits<double>::infinity()) {out[i]=mi;continue;}
    // Compare the smaller tail to avoid subtracting from one on probability scale.
    bool lower=lower_tail;
    double target=lprob;
    if(target> -0.6931471805599453094) {lower=!lower;target=log_complement(target);}
    if(terms.empty()||mui!=lm||phii!=lp||ti!=lt) {
      terms=prepare(mui,phii,ti,rule,false,false);lm=mui;lp=phii;lt=ti;
    }
    int lo=0,hi=static_cast<int>(mi);
    while(lo<hi) {
      const int mid=lo+(hi-lo)/2;
      const double lc=log_cdf(mid,mi,terms,lower);
      const bool reached=lower?lc>=target:lc<=target;
      if(reached) hi=mid; else lo=mid+1;
    }
    out[i]=lo;
  }
  return out;
}
