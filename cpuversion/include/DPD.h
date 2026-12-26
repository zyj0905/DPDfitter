//DPD class
#ifndef DPD_H 
#define DPD_H

#include "Event.h"
#include "DecayChain.h"
#include "DeviceComplex.h"

// Per-event, per-chain quantities that do not depend on the helicity indices.
// They are computed once in Amplitude::SumOverLam and reused by every
// helicity/chain sum for the same event.
struct ChainPrecomp {
    double theta1_k;
    double theta2_ij;
    double mom1_k;
    double mom2_k;
    double xi1_k;
    double xi2_k;
    double xi3_k;
    DeviceComplex lineshape;
};

class DPD{
    public:
       DPD(double myQ0){Q0 = myQ0;}//The default value is Q0 = 0.197321/0.59
       double factorial(int x);
       double power_double_int(double a, int n){
            double result(1.0);
            for(int i=0;i<n;i++){result*=a;}
            return result;
        }
       double Wigner_smallD(double J, double _M, double _Mp, double beta);
       double Wigner_smallD_Jle4(int J, int _M, int _Mp, double beta);
       DeviceComplex Wigner_bigD(double j, double mp, double m, double alpha, double beta, double gamma);
       double CG_coeff_le224(double j1, double m1, double j2, double m2, double j3, double m3);
       double CG_coeff(double j1, double m1, double j2, double m2, double j3, double m3);
       double Blatt_Weisskopf_factor(double Q, int L);
       double Helicity_LScoupling(double p, int L);
       DeviceComplex Helicity_HCcoupling(double J, double j1, double lam1, double j2, double lam2, double mom, DecayChain* mychain, int type_ls);
       DeviceComplex Dalita_plot_function(double J, double s, double nu, double lam[3], double spin[3], Event* evt, int k, DecayChain* mychain);
       DeviceComplex Dalita_plot_function(double J, double s, double nu, double lam[3], double spin[3], Event* evt, int k, DecayChain* mychain, const ChainPrecomp& pre);
    private:
        double Q0;
};
#endif //DPD_H
