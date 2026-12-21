//Dynamic class
#ifndef DYNAMIC_H 
#define DYNAMIC_H

#include "DeviceComplex.h"
#include "Event.h"
// Read-only tables used by fun5; defined once in src/DpiSplineTables.cu
extern __device__ const double Dpi_ReAmp_table[1000];
extern __device__ const double Dpi_ImAmp_table[1000];
#include <iostream>
using namespace std;

class Dynamic{
    public:
        int type;
        int num_par;
        double pars[100];

        Dynamic(){type = 1; num_par = 0;}

        Dynamic(int m_type, int m_num_par, double* m_pars){
            type = m_type; num_par = m_num_par;
            for(int i=0;i<num_par;i++){pars[i] = m_pars[i];}
        }

        Dynamic &operator=(const Dynamic& other){
            if(this == &other) return *this;
            type = other.type;
            num_par = other.num_par;
            for(int i=0;i<num_par;i++){pars[i] = other.pars[i];}
            return *this;
        }

        __device__ DeviceComplex eval(double sqrt_s, Event* evt, int idx_isobar){
            if(type==0){return fun0(sqrt_s);} //constant width BW
            if(type==1){return fun1(sqrt_s);} //constant no resonant
            if(type==2){return fun2(sqrt_s);} //BW with running width
            if(type==3){return fun3(sqrt_s);} //Flatte-like formula S-wave
            if(type==4){return fun4(sqrt_s);} //Zc lineshape with D*D (in S and D wave) contribution + the others
            if(type==5){return fun5(sqrt_s);} //Dpi S-wave based on the CubicSpline from PhysRevD.94.072001
            if(type==6){return fun6(sqrt_s, evt, idx_isobar);}//Including the triangle-plot into D1D amplitude, according to 2201.08253v2, Eq. 26
            if(type==7){return fun7(sqrt_s);} //linear amplitude a*sqrt_s+b
            if(type==8){return fun8(sqrt_s, evt, idx_isobar);} //exp(-alpha E_pi+)
            if(type==9){return fun9(sqrt_s, evt, idx_isobar);} //exp(-alpha p_pi^2)
            if(type==10){return fun10(sqrt_s);} //quadratic amplitude a*x^2+b*x+c
            printf("NO available type in eval!\n");
            return 0.0;
        }

        __device__ DeviceComplex fun0(double sqrt_s){
            double mass = pars[0];
            double width = pars[1];
            return 1.0/DeviceComplex(mass*mass-sqrt_s*sqrt_s,-mass*width);
        }

        __device__ DeviceComplex fun1(double sqrt_s){return 1.0;}


        __device__ double break_mom_zero(double M, double m1, double m2){
            double lambda = pow(M,4) + pow(m1,4) + pow(m2,4) - 2*pow(M,2)*pow(m1,2) - 2*pow(M,2)*pow(m2,2) - 2*pow(m2,2)*pow(m1,2);
            if(lambda<0){return 0.0;}
            return sqrt(fabs(lambda))/2.0/M;
        }

        __device__ double break_mom_abs(double M, double m1, double m2){
            double lambda = pow(M,4) + pow(m1,4) + pow(m2,4) - 2*pow(M,2)*pow(m1,2) - 2*pow(M,2)*pow(m2,2) - 2*pow(m2,2)*pow(m1,2);
            return sqrt(fabs(lambda))/2.0/M;
        }

        __device__ DeviceComplex break_mom_complex(double M, double m1, double m2){
            double lambda = pow(M,4) + pow(m1,4) + pow(m2,4) - 2*pow(M,2)*pow(m1,2) - 2*pow(M,2)*pow(m2,2) - 2*pow(m2,2)*pow(m1,2);
            DeviceComplex mysqrt(0,0);
            if(lambda<0){mysqrt = DeviceComplex(0,sqrt(fabs(lambda)));}
            else{mysqrt = DeviceComplex(sqrt(fabs(lambda)),0);}
            return mysqrt/2.0/M;
        }

        __device__ double Blatt_Weisskopf_factor(double Q, double Q0, int L){
            if(L==0){return 1.0;}
            if(L==1){return sqrt(2.0/(Q*Q+Q0*Q0));}
            if(L==2){return sqrt(13.0/(Q*Q*Q*Q+3.0*Q0*Q0*Q*Q+9.0*Q0*Q0*Q0*Q0));}
            if(L==3){return sqrt(277.0/(pow(Q,6)+6.0*pow(Q,4)*pow(Q0,2)+45.0*pow(Q,2)*pow(Q0,4)+225.0*pow(Q0,6)));}
            if(L==4){return sqrt(12746.0/(pow(Q,8)+10.0*pow(Q,6)*pow(Q0,2)+135.0*pow(Q,4)*pow(Q0,4)+1575.0*pow(Q,2)*pow(Q0,6)+11025.0*pow(Q0,8)));}
            if(L>4){printf("NO valid Blatt Weisskopf factor!\n");}
            return 0.0;
        }

        __device__ DeviceComplex fun2(double sqrt_s){
            double mass = pars[0];
            double width = pars[1];
            int L = pars[2];
            double Q0 = pars[3];
            double m1(0.),m2(0.);
            //if(idx_isobar==1){m1 = sqrt(evt->_mass2_dau2);m2 = sqrt(evt->_mass2_dau3);}
            //if(idx_isobar==2){m1 = sqrt(evt->_mass2_dau1);m2 = sqrt(evt->_mass2_dau3);}
            //if(idx_isobar==3){m1 = sqrt(evt->_mass2_dau1);m2 = sqrt(evt->_mass2_dau2);}
            m1 = pars[4];
            m2 = pars[5];
            
            double mom = break_mom_abs(sqrt_s,m1,m2);
            double mom0 = break_mom_abs(mass,m1,m2);
            double Gamma = width*pow(mom/mom0,2*L+1)*(mass/sqrt_s)*pow(Blatt_Weisskopf_factor(mom,Q0,L),2);
            return 1.0/DeviceComplex(mass*mass-sqrt_s*sqrt_s,-mass*Gamma);
        }

        //https://docbes3.ihep.ac.cn/DocDB/0002/000216/030/zc_memo.pdf
        //Eq.~11
        __device__ DeviceComplex fun3(double sqrt_s){
            double mass = pars[0];
            int Nchannel = (num_par-1)/3;
            DeviceComplex gterm(0,0);
            for(int i=0;i<Nchannel;i++){
                double m1,m2,g;
                g = pars[i*3+1];
                m1 = pars[i*3+2]; m2 = pars[i*3+3];
                DeviceComplex break_mom = break_mom_complex(sqrt_s,m1,m2);
                DeviceComplex phase_space = 2.0*break_mom/sqrt_s;
                gterm = gterm + g*phase_space;
            }
            DeviceComplex result = sqrt_s*sqrt_s - mass*mass + DeviceComplex(0,1)*gterm;
            return 1./result;
        }

        //Zc lineshape with D*D (in S and D wave) contribution + the others
        __device__ DeviceComplex fun4(double sqrt_s){
            double mass = pars[0];
            DeviceComplex g01 = DeviceComplex(pars[1]*cos(pars[2]),pars[1]*sin(pars[2]));
            DeviceComplex g21 = DeviceComplex(pars[3]*cos(pars[4]),pars[3]*sin(pars[4]));
            const double Q0 = 0.197321/0.59;
            double mom = break_mom_abs(sqrt_s,1.870,2.010);
            double prefix = (1./8/3.14159)*(mom/pow(sqrt_s,2))*(1/3.);
            //LS coupling
            DeviceComplex h01 = g01*pow(mom,0)*Blatt_Weisskopf_factor(mom,Q0,0);
            DeviceComplex h21 = g21*pow(mom,2)*Blatt_Weisskopf_factor(mom,Q0,2);
            //helicity coupling
            DeviceComplex H_m1_0 = sqrt(1/3.)*h01 + sqrt(2/3.)*h21;
            DeviceComplex H_0_0 = sqrt(1/3.)*h01 - sqrt(2/5.)*h21;
            DeviceComplex H_p1_0 = H_m1_0;//P-parity conversation
            //Decay Xsec
            double Gamma_DstarD = prefix*(H_m1_0.rho2()+H_0_0.rho2()+H_p1_0.rho2());
            double Gamma_others = pars[5];
            DeviceComplex result = sqrt_s*sqrt_s - mass*mass + DeviceComplex(0,1)*sqrt_s*(Gamma_DstarD+Gamma_others);

            return 1./result;
        }

        //Dpi S-wave based on the CubicSpline from PhysRevD.94.072001
        __device__ DeviceComplex fun5(double sqrt_s){
            int idx_sqrt_s = int(( sqrt_s - 2.01 )/((5.14-2.01)/1000));
            if(idx_sqrt_s<0){idx_sqrt_s=0;}
            if(idx_sqrt_s>=1000){idx_sqrt_s=999;}
            return DeviceComplex(Dpi_ReAmp_table[idx_sqrt_s],Dpi_ImAmp_table[idx_sqrt_s]);
        }

        //Including the triangle-plot into D1D amplitude, according to 2201.08253v2, Eq. 26
        __device__ DeviceComplex fun6(double sqrt_s, Event* evt, int idx_isobar){
            double mass = pars[0];
            double width = pars[1];
            //DeviceComplex BW_D1 = 1.0/DeviceComplex(sqrt_s*sqrt_s-mass*mass,mass*width);
            DeviceComplex BW_D1 = -1.0/DeviceComplex(sqrt_s*sqrt_s-mass*mass,mass*width);
            //Some input paras
            double md1 = 2.420;
            double gd1 = 0.031;
            double mdstr = 2.010;
            double md = 1.869;
            double mpi = 0.139;
            double mjpsi = 3.097;
            double hc = 0.197327;
            //double CZ = -0.177*pow(1/hc,2);
            //Float it
            double CZ = pars[2]*pow(1/hc,2);
            //double C12 = 0.005*pow(1/hc,2);
            double C12 = pars[3]*pow(1/hc,2);
            double b = 0.0;
            double mu = 1.0;
            double pi = 3.1415926;
            double a2 = -3.0;

            //First cal_I_nom
            double s = evt->_mass2_mom0;
            double M = sqrt(s);
            double m23 = sqrt(evt->sigma3_func());//for D* D, hence the order of particles should be D* D pi!
            double eps = 1E-8;
            //non negligible width of D1
            DeviceComplex m1 = md1 - 0.5*DeviceComplex(0,1)*0.0313;
            double m2 = md;
            double m3 = mdstr;
            double mk = mpi;

            DeviceComplex mu_12 = m1 * m2 / (m1 + m2);
            double mu_23 = m2 * m3 / (m2 + m3);
            DeviceComplex b12 = m1 + m2 - M;
            DeviceComplex c1 = 2 * mu_12 * b12;

            double ek = (s - m23*m23 + mk*mk)/(2*M);
            double qk = break_mom_abs(M,mk,m23);
            double c2 = 2*mu_23*(m2 + m3 + ek - M) + qk*qk * mu_23 / m3;
            double a = pow(mu_23*qk/m3,2);

            DeviceComplex fac = mu_12*m3/(2*pi*qk) * 1.0/(8*m1*md*mdstr);
            DeviceComplex arc1 = ( 0.5*(c2 - c1)/ (a*(c1 - DeviceComplex(0,1)*eps)).sqrt() ).atan();
            DeviceComplex arc2 = ( 0.5*(c2 - c1 - 2*a)/(a*(c2 - a - DeviceComplex(0,1)*eps)).sqrt() ).atan();
            DeviceComplex cal_I_nom = fac*(arc1 - arc2);

            //Then cal_G_nom
            double w = m23;
            double sprime = w*w;
            double delta = md*md- mdstr*mdstr;
            double qcm = break_mom_abs(w,md,mdstr);
            double prefix = (1.0/16.0/pi/pi);
            double term1 = a2+2*log(md/mu)+2*(mdstr*mdstr-md*md+sprime)/2.0/sprime*log(mdstr/md);
            DeviceComplex term2 = qcm/w*(
                (DeviceComplex(sprime-delta+2*qcm*w,0)).ln()
                +(DeviceComplex(sprime+delta+2*qcm*w,0)).ln()
                -(DeviceComplex(-sprime+delta+2*qcm*w,0)).ln()
                -(DeviceComplex(-sprime-delta+2*qcm*w,0)).ln()
            );
            DeviceComplex cal_G_nom = prefix*(term1+term2);

            //Then cal_G_jpsipi_nom
            double a2p = -2.77;
            delta = mjpsi*mjpsi - mpi*mpi;
            qcm = break_mom_abs(w,mjpsi,mpi);
            term1 = a2p+2*log(mjpsi/mu)+2*(mpi*mpi-mjpsi*mjpsi+sprime)/2.0/sprime*log(mpi/mjpsi);
            term2 = qcm/w*(
                (DeviceComplex(sprime-delta+2*qcm*w,0)).ln()
                +(DeviceComplex(sprime+delta+2*qcm*w,0)).ln()
                -(DeviceComplex(-sprime+delta+2*qcm*w,0)).ln()
                -(DeviceComplex(-sprime-delta+2*qcm*w,0)).ln()
            );
            DeviceComplex cal_G_jpsipi_nom = prefix*(term1+term2);

            //Then cal_T
            double V12 = C12*4*sqrt(mjpsi*mpi*md*mdstr);
            double V22_slaph = (CZ+b/2.0/(md+mdstr)*(s-pow(md+mdstr,2)));
            double V22 = V22_slaph * 4*sqrt(md*mdstr*md*mdstr);
            DeviceComplex g1 = cal_G_jpsipi_nom;
            DeviceComplex g2 = cal_G_nom;
            DeviceComplex den = 1 - g2*V22 - g1*g2*V12*V12;
            DeviceComplex num22 = V22 + g1*V12*V12;
            DeviceComplex cal_T = num22/den;

            DeviceComplex T22 = cal_T;
            DeviceComplex I = cal_I_nom;

            return BW_D1 + T22 * I;    
        }

        //linear amplitude ax+b, x=sqrt_s, pars[0]=a, pars[1]=b
        __device__ DeviceComplex fun7(double sqrt_s){
            return DeviceComplex(pars[0]*sqrt_s + pars[1], 0.0);
        }

        //exp(-alpha E_pi+), E_pi+ in the mother rest frame; pars[0]=alpha
        __device__ DeviceComplex fun8(double sqrt_s, Event* evt, int idx_isobar){
            double s = evt->_mass2_mom0;
            double mpi2 = evt->_mass2_dau3;
            double sigma3 = evt->sigma3_func();
            double Epi = (s + mpi2 - sigma3)/(2.0*sqrt(s));
            double alpha = pars[0];
            return DeviceComplex(exp(-alpha*Epi), 0.0);
        }

        //exp(-alpha p_pi^2), p_pi in the e+e- CM (mother) frame; pars[0]=alpha
        __device__ DeviceComplex fun9(double sqrt_s, Event* evt, int idx_isobar){
            double s = evt->_mass2_mom0;
            double mpi2 = evt->_mass2_dau3;
            double sigma3 = evt->sigma3_func();
            double Epi = (s + mpi2 - sigma3)/(2.0*sqrt(s));
            double ppi2 = Epi*Epi - mpi2;
            if(ppi2 < 0.0){ppi2 = 0.0;}
            double alpha = pars[0];
            return DeviceComplex(exp(-alpha*ppi2), 0.0);
        }

        //quadratic amplitude a*x^2+b*x+c, x=sqrt_s; pars[0]=a, pars[1]=b, pars[2]=c
        __device__ DeviceComplex fun10(double sqrt_s){
            return DeviceComplex(pars[0]*sqrt_s*sqrt_s + pars[1]*sqrt_s + pars[2], 0.0);
        }
};

#endif //DYNAMIC_H
