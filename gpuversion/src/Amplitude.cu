//The overall amplitude based on DPD and sum over the decay chains
#include "../include/Amplitude.h"

__device__ void Amplitude::SumDecayChainAllNu(Event* evt, double lam[3], const ChainPrecomp* pre, DeviceComplex* B, int nNu){
    DPD DPD_obj(myQ0);
    for(int iNu=0;iNu<nNu;iNu++){
        double nu = -spin_mom + iNu;
        DeviceComplex DPD_sum(0.0,0.0);
        for(int idx_chain=0;idx_chain<nchain;idx_chain++){
            double spin_isobar = array_chain[idx_chain].intermediate.spin;
            int idx_isobar = array_chain[idx_chain].idx_isobar;
            DPD_sum = DPD_sum + DPD_obj.Dalita_plot_function(spin_mom,spin_isobar,nu,lam,spin_dau,evt,idx_isobar,&(array_chain[idx_chain]),pre[idx_chain])
            *pre[idx_chain].lineshape;
        }
        B[iNu] = DPD_sum;
    }
}

__device__ DeviceComplex Amplitude::Amp_Secondary_Decay(Event* evt, double lam, int type){
    DPD DPD_obj(myQ0);
    //Vpp vertex
    if(type==0){
        return (DPD_obj.Wigner_bigD(1,lam,0,evt->_second_phi,evt->_second_theta,0)).conjugate();
    }
    return 1;
}

__device__ double Amplitude::SumOverLam(Event* evt){
    //Everything that depends only on the event and the chain (not on the fit
    //parameters or on the helicity indices) is evaluated once here instead of
    //once per helicity combination.
    ChainPrecomp pre[20];
    for(int idx_chain=0;idx_chain<nchain;idx_chain++){
        int idx_isobar = array_chain[idx_chain].idx_isobar;
        double sqrt_s(0.0);
        if(idx_isobar==1){sqrt_s = sqrt(evt->_sigma1);}
        if(idx_isobar==2){sqrt_s = sqrt(evt->_sigma2);}
        if(idx_isobar==3){sqrt_s = sqrt(evt->sigma3_func());}

        pre[idx_chain].lineshape = array_chain[idx_chain].intermediate.dynamic.eval(sqrt_s,evt,idx_isobar);
        pre[idx_chain].theta1_k = evt->alignment_angle_func(idx_isobar);
        pre[idx_chain].theta2_ij = evt->scatter_angle_func(idx_isobar);
        pre[idx_chain].mom1_k = evt->break_mom1_func(idx_isobar);
        pre[idx_chain].mom2_k = evt->break_mom2_func(idx_isobar);
        pre[idx_chain].xi1_k = evt->wrotation_angle_func(1,idx_isobar);
        pre[idx_chain].xi2_k = evt->wrotation_angle_func(2,idx_isobar);
        pre[idx_chain].xi3_k = evt->wrotation_angle_func(3,idx_isobar);
    }

    int nLam = int(2*spin_mom+1);
    DPD DPD_obj(myQ0);
    //Wigner big-D only depends on the event angles and on (Lam, nu); it is
    //shared by all Dalitz helicity combinations below.
    DeviceComplex wD[10][10];
    for(int iLam=0;iLam<nLam;iLam++){
        double Lam = -spin_mom + iLam;
        for(int iNu=0;iNu<nLam;iNu++){
            double nu = -spin_mom + iNu;
            wD[iLam][iNu] = (DPD_obj.Wigner_bigD(spin_mom,Lam,nu,evt->_alpha,evt->_beta,evt->_gamma)).conjugate();
        }
    }

    DeviceComplex Lam_sum(0.0);
    double lam[3] = {0.0};
    for(double lam1=-spin_dau[0];lam1<=spin_dau[0];lam1++){
        for(double lam2=-spin_dau[1];lam2<=spin_dau[1];lam2++){
            for(double lam3=-spin_dau[2];lam3<=spin_dau[2];lam3++){
                lam[0] = lam1; lam[1] = lam2; lam[2] = lam3;
                if(idx_sec==1 && lam1!=spin_dau[0]){continue;}
                if(idx_sec==2 && lam2!=spin_dau[1]){continue;}
                if(idx_sec==3 && lam3!=spin_dau[2]){continue;}

                //Amplitude summed over the decay chains for every nu is
                //independent of Lam; compute it once and reuse it for all Lam.
                DeviceComplex A[10];
                for(int iLam=0;iLam<nLam;iLam++){A[iLam] = DeviceComplex(0.0,0.0);}
                if(idx_sec==-1){
                    DeviceComplex B[10];
                    SumDecayChainAllNu(evt,lam,pre,B,nLam);
                    for(int iLam=0;iLam<nLam;iLam++){
                        for(int iNu=0;iNu<nLam;iNu++){A[iLam] = A[iLam] + wD[iLam][iNu]*B[iNu];}
                    }
                }
                else{
                    for(double lam_sec=-spin_dau[idx_sec-1];lam_sec<=spin_dau[idx_sec-1];lam_sec++){
                        lam[idx_sec-1] = lam_sec;
                        DeviceComplex B[10];
                        SumDecayChainAllNu(evt,lam,pre,B,nLam);
                        DeviceComplex sec_decay = Amp_Secondary_Decay(evt,lam_sec,type_sec);
                        for(int iLam=0;iLam<nLam;iLam++){
                            DeviceComplex tmp(0.0,0.0);
                            for(int iNu=0;iNu<nLam;iNu++){tmp = tmp + wD[iLam][iNu]*B[iNu];}
                            A[iLam] = A[iLam] + sec_decay*tmp;
                        }
                    }
                }

                for(int iLam=0;iLam<nLam;iLam++){
                    for(int iLamp=0;iLamp<nLam;iLamp++){
                        double sdm = Spin_Density_Matrix[iLam*nLam+iLamp];
                        if(sdm==0){continue;}
                        if(iLam==iLamp){Lam_sum = Lam_sum + A[iLam].rho2()*sdm;}
                        else{Lam_sum = Lam_sum + (A[iLam]*A[iLamp].conjugate())*sdm;}
                    }
                }
            }
        }
    }
    return Lam_sum.real;
}
