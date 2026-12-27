// Native counterpart of ReceiverIterations.m. Build with mex -R2018a.
#include "mex.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

using C = std::complex<double>;
using Vec = std::vector<double>;
static void check(bool ok) {
    if (!ok) mexErrMsgIdAndTxt("umpa:input","Invalid shape, type, or receiver configuration.");
}
static C sample(const mxArray *p, size_t i) {
    if (!mxIsComplex(p)) return C(mxGetDoubles(p)[i],0);
    const auto &a=mxGetComplexDoubles(p)[i];
    return C(a.real,a.imag);
}
static size_t dim(const mxArray *p,size_t i) {
    return i<mxGetNumberOfDimensions(p)?mxGetDimensions(p)[i]:1;
}
static void run(mxArray **out,const mxArray **in) {
    const auto K=dim(in[0],0), T=dim(in[0],1), M=dim(in[2],0), L=dim(in[1],2);
    const double n0=mxGetScalar(in[3]), count=mxGetScalar(in[4]);
    const bool aided=mxIsLogicalScalarTrue(in[6]);
    check(K && T && L && M>=2 && std::isfinite(n0) && n0>0);
    check(count>=1 && count<=100 && count==std::floor(count));
    check(mxGetNumberOfDimensions(in[0])==2 && mxGetNumberOfDimensions(in[1])<=3);
    check(dim(in[1],0)==K && dim(in[1],1)==K && mxGetNumberOfElements(in[2])==M);
    check(dim(in[5],0)==M && dim(in[5],1)==K && dim(in[5],2)==T && mxGetNumberOfDimensions(in[5])<=3);
    const size_t I=static_cast<size_t>(count);
    // Limit temporary sizes before multiplying dimensions.
    check(double(K)*K*M*M*L<=1e8 && double(K)*K*M*T<=1e8 && double(K)*T*M*I<=1e8);
    const mwSize dd[]={K,T,I}, sd[]={M,K,T,I};
    out[0]=mxCreateNumericArray(3,dd,mxDOUBLE_CLASS,mxREAL);
    out[1]=mxCreateNumericArray(4,sd,mxDOUBLE_CLASS,mxREAL);
    auto dec=mxGetDoubles(out[0]), score=mxGetDoubles(out[1]);
    Vec pairs(M*M*K*K*L),phi(M*K*T),nu(M*K*K*T),mu(M*K*K);
    Vec hist(M*K*K),bias(M*K),msg(M),total(M);
    auto edge=[=](size_t u,size_t v){return M*(u+K*v);};
    auto pair=[&](size_t u,size_t v,size_t lag,size_t a,size_t b)->double&{
        return pairs[a+M*(b+M*(u+K*(v+K*lag)))];
    };
    auto decision=[=](size_t u,size_t t,size_t it){
        return static_cast<size_t>(dec[u+K*(t+T*it)])-1;
    };
    for(size_t u=0;u<K;u++) {
        for(size_t v=0;v<K;v++) for(size_t lag=0;lag<L;lag++) {
            C g=sample(in[1],u+K*(v+K*lag));
            for(size_t a=0;a<M;a++) for(size_t b=0;b<M;b++)
                pair(u,v,lag,a,b)=(-2/n0)*std::real(std::conj(sample(in[2],a))*sample(in[2],b)*g);
        }
        for(size_t t=0;t<T;t++) for(size_t a=0;a<M;a++) {
            const C x=sample(in[2],a);
            phi[a+M*(u+K*t)]=(2*std::real(std::conj(x)*sample(in[0],u+K*t))
                -std::norm(x)*sample(in[1],u+K*u).real())/n0;
        }
    }
    if(aided) {
        std::copy_n(mxGetDoubles(in[5]),M*K*T,score);
        for(size_t i=0;i<K*T;i++){
            auto s=score+M*i;
            dec[i]=1+(std::max_element(s,s+M)-s);
        }
    }
    for(size_t it=aided?1:0;it<I;it++) for(size_t t=0;t<T;t++) {
        std::fill(hist.begin(),hist.end(),0);
        std::fill(bias.begin(),bias.end(),0);
        std::fill(mu.begin(),mu.end(),0);
        for(size_t u=0;u<K;u++) for(size_t v=0;v<K;v++) {
            for(size_t d=1;d<L && d<=t;d++)
                for(size_t a=0;a<M;a++)
                    hist[edge(u,v)+a]+=pair(u,v,d,a,decision(v,t-d,it));
            if(it) for(size_t d=1;d<L && t+d<T;d++)
                for(size_t a=0;a<M;a++)
                    bias[u*M+a]+=pair(v,u,d,decision(v,t+d,it-1),a);
        }
        auto incoming=[&](size_t v,size_t u){return nu.data()+M*K*K*t+edge(v,u);};
        for(int rev=0;rev<2;rev++) for(size_t pos=0;pos<K;pos++) {
            const size_t u=rev?K-1-pos:pos;
            for(size_t j=0;j<pos;j++) {
                const size_t v=rev?K-1-j:j;
                for(size_t a=0;a<M;a++) {
                    if(aided) msg[a]=pair(u,v,0,a,decision(v,t,0));
                    else {
                        msg[a]=-std::numeric_limits<double>::infinity();
                        for(size_t b=0;b<M;b++) {
                            const size_t ix=edge(v,u)+b;
                            msg[a]=std::max(msg[a],pair(u,v,0,a,b)+(mu[ix]+hist[ix]));
                        }
                    }
                    msg[a]+=hist[edge(u,v)+a];
                }
                double peak=*std::max_element(msg.begin(),msg.end());
                for(size_t a=0;a<M;a++) incoming(v,u)[a]=msg[a]-peak;
            }
            for(size_t a=0;a<M;a++) {
                total[a]=phi[a+M*(u+K*t)]+hist[edge(u,u)+a];
                for(size_t v=0;v<K;v++) total[a]+=incoming(v,u)[a];
                for(size_t j=pos+1;j<K;j++) {
                    const size_t v=rev?K-1-j:j;
                    mu[edge(u,v)+a]=total[a]-incoming(v,u)[a];
                }
                if(rev) total[a]+=bias[u*M+a];
            }
            if(rev) {
                auto peak=std::max_element(total.begin(),total.end());
                const size_t i=u+K*(t+T*it);
                dec[i]=1+(peak-total.begin());
                for(size_t a=0;a<M;a++) score[i*M+a]=total[a]-*peak;
            }
        }
    }
}
void mexFunction(int nlhs,mxArray **out,int nrhs,const mxArray **in){
    check(nrhs==7 && nlhs==2);
    for(int i=0;i<6;i++) check(mxIsDouble(in[i]) && !mxIsSparse(in[i]));
    for(int i=3;i<6;i++) check(!mxIsComplex(in[i]));
    check(mxGetNumberOfElements(in[3])==1 && mxGetNumberOfElements(in[4])==1);
    check(mxIsLogicalScalar(in[6]));
    try { run(out,in); }
    catch(const std::exception &e){mexErrMsgIdAndTxt("umpa:runtime","%s",e.what());}
}
