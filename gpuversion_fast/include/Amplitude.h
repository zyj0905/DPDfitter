//Amplitude class
#ifndef AMPLITUDE_H
#define AMPLITUDE_H

#include "DecayChain.h"
#include "DPD.h"

class Amplitude{
    public:
        double spin_mom; double spin_dau[3];
        double Spin_Density_Matrix[100];
        int nLam_used;
        int lam_used[10];
        int nchain;
        DecayChain array_chain[20];
        //Secondary decays
        int idx_sec; int type_sec;
        double myQ0;

        Amplitude(particle particle_list[4]){
            spin_mom = particle_list[0].spin; spin_dau[0] = particle_list[1].spin; spin_dau[1] = particle_list[2].spin; spin_dau[2] = particle_list[3].spin;
            nchain = 0;
            idx_sec = -1; type_sec = -1;
            int nLam = int(2*spin_mom+1);
            nLam_used = nLam;
            for(int i=0;i<nLam;i++){ lam_used[i] = i; }
        }
        //The geometry tensor only stores the Lam values that can contribute
        //to the spin-density-matrix sum.
        void Update_used_lam(){
            int nLam = int(2*spin_mom+1);
            bool used[10];
            for(int i=0;i<10;i++){ used[i] = false; }
            for(int i=0;i<nLam;i++){
                for(int j=0;j<nLam;j++){
                    if(Spin_Density_Matrix[i*nLam+j] != 0.0){ used[i] = true; used[j] = true; }
                }
            }
            nLam_used = 0;
            for(int i=0;i<nLam;i++){ if(used[i]){ lam_used[nLam_used] = i; nLam_used++; } }
            if(nLam_used==0){
                nLam_used = nLam;
                for(int i=0;i<nLam;i++){ lam_used[i] = i; }
            }
        }
        void AddDecayChain(DecayChain chain){array_chain[nchain] = chain;nchain++;}
        void SetSDM(double* SDM){for(int i=0;i<pow(int(spin_mom*2+1),2);i++){ Spin_Density_Matrix[i] = SDM[i];} Update_used_lam();}
        void SetmyQ0(double Q0){myQ0 = Q0;}
        void Add_Secondary_Decay(int m_type_sec, int m_idx_sec){type_sec = m_type_sec;idx_sec = m_idx_sec;}

        int Get_total_LS1coeff_par(){
            int sum(0);
            for(int idx_chain=0;idx_chain<nchain;idx_chain++){sum = sum + array_chain[idx_chain].N1_LS;}
            return sum;
        }

        int Get_total_LS2coeff_par(){
            int sum(0);
            for(int idx_chain=0;idx_chain<nchain;idx_chain++){sum = sum + array_chain[idx_chain].N2_LS;}
            return sum;
        }

        int Get_total_dynamic_par(){
            int sum(0);
            for(int idx_chain=0;idx_chain<nchain;idx_chain++){
                sum = sum + array_chain[idx_chain].intermediate.dynamic.num_par;
            }
            return sum;
        }

        //Number of outer final-state helicity configurations.  A daughter
        //with a secondary decay is handled inside the secondary amplitude, so
        //its outer placeholder helicity is not counted here.
        int Get_nOuter(){
            int n = 1;
            for(int i=0;i<3;i++){
                if(idx_sec == i+1){ continue; }
                n *= int(2*spin_dau[i]+1);
            }
            return n;
        }

        //Number of (LS1,LS2) term pairs of all decay chains. The geometry
        //tensor has one element per pair.
        int Get_total_LS_pairs(){
            int sum(0);
            for(int idx_chain=0;idx_chain<nchain;idx_chain++){
                int n1 = array_chain[idx_chain].N1_LS;
                int n2 = array_chain[idx_chain].N2_LS;
                if(n1>0 && n2>0){ sum = sum + n1*n2; }
            }
            return sum;
        }

        __device__ DeviceComplex Amp_Secondary_Decay(Event* evt, double lam, int type);

        //Fill the geometry tensor of one event. The layout is
        //[LS pair][outer helicity configuration][used Lam][event].
        __device__ void PrecomputeGeometry(Event* evt, DeviceComplex* geom_out, int nevent, int event_idx);

        //Evaluate the amplitude squared of one event using the precomputed
        //geometry tensor.
        __device__ double SumOverLam(Event* evt, const DeviceComplex* geom, const DeviceComplex* pair_coeff, int nevent, int event_idx);

};
#endif //AMPLITUDE_H
