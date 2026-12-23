// Fixed benchmark arithmetic on anonymous categories. Only paired counts and summaries leave the driver.
#include <algorithm>
#include <cmath>
#include <cstdint>

// Evaluate the original symmetric conditional using row inner products instead of a dense coupling array.
extern "C" int fold_counts(int n, int width, const uint8_t* train, const double* coeff,
                           const int* starts, const uint16_t* order, const double* uniforms,
                           uint8_t* scratch, int draws, int sweeps) {
    constexpr int q=21;
    if (n<2 || n>80 || width<1 || width>353 || draws>150 || sweeps>500) return 1;
    double same[80], projection[80], previous[80], logits[q], mass[q];
    int distinct[353], representative[353][q], columns[353][q];
    // All categories absent from a given column have identical fitted contributions there.
    for (int i=0;i<width;++i) {
        bool seen[q]={};
        for (int k=0;k<n;++k) seen[train[i*n+k]]=true;
        int count=0,missing=-1;
        for (int a=0;a<q;++a) {
            if (!seen[a] && missing<0) missing=a;
            representative[i][a]=seen[a] ? a : missing;
            if (representative[i][a]==a) columns[i][count++]=a;
        }
        distinct[i]=count;
    }
    for (int d=0;d<draws;++d) {
        auto x=scratch+d*width;
        // The two extra units in the match count account for the unhalved intercept.
        std::fill_n(same,n,2.);
        std::fill_n(projection,n,0.);
        for (int i=0;i<width;++i) {
            x[i]=train[i*n+starts[d]];
            auto row=coeff+(q*i+x[i])*n;
            for (int k=0;k<n;++k) {
                same[k]+=(train[i*n+k]==x[i]);
                projection[k]+=row[k];
            }
        }
        for (int t=0;t<sweeps*width;++t) {
            int i=*order++;
            auto obs=train+i*n;
            auto block=coeff+(q*i)*n;
            auto old=block+x[i]*n;
            for (int k=0;k<n;++k) {
                same[k]-=(obs[k]==x[i]);
                previous[k]=projection[k]-old[k];
            }
            // Accumulate both directions of the symmetric fit, excluding the current site.
            for (int r=0;r<distinct[i];++r) {
                int a=columns[i][r];
                auto w=block+a*n;
                double sum=0;
                #pragma clang loop vectorize(enable)
                for (int k=0;k<n;++k) sum+=w[k]*same[k];
                logits[a]=sum;
            }
            for (int k=0;k<n;++k) logits[obs[k]]+=previous[k];
            double top=logits[columns[i][0]];
            for (int r=1;r<distinct[i];++r) top=std::max(top,logits[columns[i][r]]);
            for (int r=0;r<distinct[i];++r) {
                int a=columns[i][r];
                mass[a]=std::exp(.5*(logits[a]-top));
            }
            double total=0;
            for (int a=0;a<q;++a) total+=mass[representative[i][a]];
            if (!(total>0 && std::isfinite(total))) return 2;
            double u=*uniforms++ * total;
            int a=0;
            while (a<q-1 && (u-=mass[representative[i][a]])>=0) ++a;
            auto now=block+a*n;
            for (int k=0;k<n;++k) {
                same[k]+=(obs[k]==a);
                projection[k]=previous[k]+now[k];
            }
            x[i]=a;
        }
    }
    return 0;
}
