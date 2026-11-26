// Exact GMP accelerator for the all-partition lower bound in PROOF_NOTES, §8.
// Usage: envelope_scan FIRST LAST FACTOR [focused]. The focused mesh inserts
// additional rational nodes near the origin while retaining the whole 4m mesh.
#include <gmpxx.h>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

using Integer = mpz_class;
static_assert(sizeof(long) >= 8, "mesh arithmetic requires a 64-bit long");

struct Result { int missing = 0; int first = 0; };

static Result verify_order(int m, int factor, bool focused) {
    const int n = m/2, mesh = m*factor;
    std::vector<Integer> w(m);
    std::vector<int> signs(m, 0), low(n+1), high(n+1);
    Integer J, Y, nextJ, nextY, change, increment, base, left, right;
    for (int i=1; i<mesh; ++i) {
        if (focused && (24*i<mesh || 12*i>mesh) && i%(factor/4)!=0) continue;
        const long g = std::gcd(i,mesh-i);
        const long p = -(i/g)*(i/g), q = ((mesh-i)/g)*((mesh-i)/g);
        mpz_ui_pow_ui(base.get_mpz_t(),q,n);
        J=base;
        Y=0;
        for (long k=m; k>0; --k) {
            const long l=m-k;
            // J=q^n J_{k,l}(p/q), Y=q^n t J'_{k,l}(t).
            change=(k-l-1)*((q-p)*Y+(k*p)*J);
            mpz_divexact_ui(nextJ.get_mpz_t(),change.get_mpz_t(),q*k*(l+1));
            mpz_divexact_ui(increment.get_mpz_t(),Y.get_mpz_t(),k);
            w[k-1]=increment+nextJ;
            nextJ+=J;
            change=((k-l-1)*p)*(k*J-Y);
            mpz_divexact_ui(nextY.get_mpz_t(),change.get_mpz_t(),k*q);
            nextY+=Y;
            std::swap(J,nextJ);
            std::swap(Y,nextY);
        }
        for (int k=1; k<m; ++k) w[k]+=w[k-1];
        base+=w[m-1];
        int minIndex=1, maxIndex=1;
        for (int k=1; k<=(m-1)/2; ++k) {
            if (w[k]*minIndex<w[minIndex]*k) minIndex=k;
            if (w[k]*maxIndex>w[maxIndex]*k) maxIndex=k;
            low[k]=minIndex;
            high[k]=maxIndex;
        }
        for (int b=1; b<=m-2; ++b) {
            const int rest=m-b, degree=std::min(n,rest-1);
            if (signs[b]==degree-1) continue;
            const int cap=std::min(b,rest-1);
            const bool seekNegative=signs[b]%2==0;
            const int index=seekNegative ? low[cap] : high[cap];
            left=(base-w[b])*index;
            right=w[index]*rest;
            if (seekNegative ? left<right : left>right) ++signs[b];
        }
    }
    Result result;
    for (int b=1; b<=m-2; ++b) {
        if (signs[b]==std::min(n,m-b-1)-1) continue;
        if (!result.missing) result.first=b;
        ++result.missing;
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc!=4 && argc!=5) return 2;
    const int first=std::atoi(argv[1]), last=std::atoi(argv[2]), factor=std::atoi(argv[3]);
    const bool focused=argc==5 && std::string(argv[4])=="focused";
    if (first<5 || last<first || last>2000 || factor<1 || factor>64 ||
        (argc==5 && (!focused || factor%4!=0))) return 2;
    #pragma omp parallel for schedule(dynamic)
    for (int m=last; m>=first; --m) {
        const auto r=verify_order(m,factor,focused);
        std::ostringstream line;
        line<<m<<" "<<factor<<" "<<r.missing<<" "<<r.first<<"\n";
        #pragma omp critical
        { std::cout<<line.str(); }
    }
}
