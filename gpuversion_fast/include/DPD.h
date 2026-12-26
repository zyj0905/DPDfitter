//DPD class
#ifndef DPD_H
#define DPD_H

#include "Event.h"
#include "DecayChain.h"
#include "DeviceComplex.h"

// Sign of (-1)^k for integer k.
__device__ inline double int_pow_minus1(int k){ return (k & 1) ? -1.0 : 1.0; }

//Per-event, per-chain geometry. It depends only on the event and on the
//decay-chain quantum numbers, not on the fit parameters or helicities.
struct ChainGeometry {
    double theta1_k;
    double theta2_ij;
    double mom1_k;
    double mom2_k;
    double xi1_k;
    double xi2_k;
    double xi3_k;
};

class DPD{
    public:
        __device__ DPD(double myQ0){Q0 = myQ0;}//The default value is Q0 = 0.197321/0.59
        __device__ double factorial(int x);
        __device__ double power_double_int(double a, int n){
            double result(1.0);
            for(int i=0;i<n;i++){result*=a;}
            return result;
        }
        __device__ double Wigner_smallD(double J, double _M, double _Mp, double beta);
        __device__ double Wigner_smallD_Jle4(int J, int _M, int _Mp, double beta);
        __device__ DeviceComplex Wigner_bigD(double j, double mp, double m, double alpha, double beta, double gamma);
        __device__ double CG_coeff_le224(double j1, double m1, double j2, double m2, double j3, double m3);
        __device__ double CG_coeff(double j1, double m1, double j2, double m2, double j3, double m3);
        __device__ double Blatt_Weisskopf_factor(double Q, int L);
        __device__ double Helicity_LScoupling(double p, int L);

        //One LS-term contribution to the helicity coupling, without the
        //LS coefficient. The coefficient is applied later when the amplitude
        //is evaluated for the current fit parameters.
        __device__ DeviceComplex Helicity_HCcouplingTerm(double J, double j1, double lam1, double j2, double lam2, double mom, DecayChain* mychain, int type_ls, int idx_ls);

    private:
        double Q0;
};
#endif //DPD_H
