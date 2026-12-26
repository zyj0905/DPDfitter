//The overall amplitude based on DPD and sum over the decay chains
#include "../include/Amplitude.h"

//The amplitude is linear in the LS couplings. Everything that depends only
//on the event and on the decay-chain quantum numbers is therefore computed
//once and stored in a geometry tensor. At each fit step only the lineshape,
//the LS coefficients and the spin-density-matrix sum are recalculated.

__device__ DeviceComplex Amplitude::Amp_Secondary_Decay(Event* evt, double lam, int type){
    DPD DPD_obj(myQ0);
    //Vpp vertex
    if(type==0){
        return (DPD_obj.Wigner_bigD(1,lam,0,evt->_second_phi,evt->_second_theta,0)).conjugate();
    }
    return 1;
}

//Geometric amplitude of one decay chain and one pair of LS terms, for all
//nu and a fixed lam configuration. The LS coefficients are not included.
__device__ void ComputeGeometryForPair(
    DPD& dpd,
    double J, double s, double nu0,
    double lam[3], double spin[3], int nNu,
    int k, DecayChain* chain,
    const ChainGeometry& chain_geom,
    int i_ls1, int i_ls2,
    DeviceComplex* B)
{
    double theta1_k = chain_geom.theta1_k;
    double theta2_ij = chain_geom.theta2_ij;
    double mom1_k = chain_geom.mom1_k;
    double mom2_k = chain_geom.mom2_k;
    double xi1_k = chain_geom.xi1_k;
    double xi2_k = chain_geom.xi2_k;
    double xi3_k = chain_geom.xi3_k;

    //Map the isobar index k to the helicity labels used below.
    double spin_i(-1),spin_j(-1),spin_k(-1);
    if(k==1){spin_i = spin[1]; spin_j = spin[2]; spin_k = spin[0];}
    if(k==2){spin_i = spin[2]; spin_j = spin[0]; spin_k = spin[1];}
    if(k==3){spin_i = spin[0]; spin_j = spin[1]; spin_k = spin[2];}
    double lamp_1(-1),lamp_2(-1),lamp_3(-1);

    for(int iNu=0;iNu<nNu;iNu++){ B[iNu] = DeviceComplex(0.0,0.0); }
    double wd1[10];

    for(double tau=-s;tau<=+s;tau++){
        for(double lamp_i = -spin_i; lamp_i<=spin_i; lamp_i++){
            for(double lamp_j = -spin_j; lamp_j<=spin_j; lamp_j++){
                for(double lamp_k = -spin_k; lamp_k<=spin_k; lamp_k++){
                    bool any_wd1_nonzero = false;
                    for(int iNu=0;iNu<nNu;iNu++){
                        double nu = nu0 + iNu;
                        wd1[iNu] = dpd.Wigner_smallD(J,nu,tau-lamp_k,theta1_k);
                        if(wd1[iNu] != 0.0){ any_wd1_nonzero = true; }
                    }
                    if(!any_wd1_nonzero){continue;}

                    double sign1 = int_pow_minus1((int)(spin_k-lamp_k));
                    DeviceComplex K1 = sign1*dpd.Helicity_HCcouplingTerm(J,s,tau,spin_k,lamp_k,mom1_k,chain,1,i_ls1);

                    double wigner_smallD2 = dpd.Wigner_smallD(s,tau,lamp_i-lamp_j,theta2_ij);
                    if(wigner_smallD2==0){continue;}

                    double sign2 = int_pow_minus1((int)(spin_j-lamp_j));
                    DeviceComplex K2 = sign2*dpd.Helicity_HCcouplingTerm(s,spin_i,lamp_i,spin_j,lamp_j,mom2_k,chain,2,i_ls2);

                    if(k==1){lamp_1 = lamp_k; lamp_2 = lamp_i; lamp_3 = lamp_j;}
                    if(k==2){lamp_1 = lamp_j; lamp_2 = lamp_k; lamp_3 = lamp_i;}
                    if(k==3){lamp_1 = lamp_i; lamp_2 = lamp_j; lamp_3 = lamp_k;}

                    double rotation0 = dpd.Wigner_smallD(spin[0],lamp_1,lam[0],xi1_k);
                    double rotation1 = dpd.Wigner_smallD(spin[1],lamp_2,lam[1],xi2_k);
                    double rotation2 = dpd.Wigner_smallD(spin[2],lamp_3,lam[2],xi3_k);

                    for(int iNu=0;iNu<nNu;iNu++){
                        double w1 = wd1[iNu];
                        if(w1 == 0.0){continue;}
                        DeviceComplex rslt = w1*K1;
                        rslt = rslt*wigner_smallD2;
                        rslt = rslt*K2;
                        rslt = rslt*rotation0;
                        rslt = rslt*rotation1;
                        rslt = rslt*rotation2;
                        B[iNu] = rslt + B[iNu];
                    }
                }
            }
        }
    }

    double prefix = sqrt(2*J+1)*sqrt(2*s+1);
    for(int iNu=0;iNu<nNu;iNu++){ B[iNu] = B[iNu]*prefix; }
}

__device__ void Amplitude::PrecomputeGeometry(Event* evt, DeviceComplex* geom_out, int nevent, int event_idx){
    int nNu = int(2*spin_mom+1);
    double nu0 = -spin_mom;

    //Event geometry of every chain, independent of the fit parameters.
    ChainGeometry chain_geom[20];
    for(int c=0;c<nchain;c++){
        int idx_isobar = array_chain[c].idx_isobar;
        chain_geom[c].theta1_k = evt->alignment_angle_func(idx_isobar);
        chain_geom[c].theta2_ij = evt->scatter_angle_func(idx_isobar);
        chain_geom[c].mom1_k = evt->break_mom1_func(idx_isobar);
        chain_geom[c].mom2_k = evt->break_mom2_func(idx_isobar);
        chain_geom[c].xi1_k = evt->wrotation_angle_func(1,idx_isobar);
        chain_geom[c].xi2_k = evt->wrotation_angle_func(2,idx_isobar);
        chain_geom[c].xi3_k = evt->wrotation_angle_func(3,idx_isobar);
    }

    DPD dpd(myQ0);

    //Wigner big-D only depends on the event angles and on (Lam,nu).
    DeviceComplex wD[10][10];
    for(int iUsed=0;iUsed<nLam_used;iUsed++){
        int iLam = lam_used[iUsed];
        double Lam = -spin_mom + iLam;
        for(int iNu=0;iNu<nNu;iNu++){
            double nu = -spin_mom + iNu;
            wD[iUsed][iNu] = (dpd.Wigner_bigD(spin_mom,Lam,nu,evt->_alpha,evt->_beta,evt->_gamma)).conjugate();
        }
    }

    int nOuter = 1;
    for(int i=0;i<3;i++){
        if(idx_sec == i+1){ continue; }
        nOuter *= int(2*spin_dau[i]+1);
    }

    //The pair index must follow the same order as in Update_pair_coeff:
    //chain order, then LS1, then LS2.
    int pair = 0;
    for(int c=0;c<nchain;c++){
        int n1 = array_chain[c].N1_LS;
        int n2 = array_chain[c].N2_LS;
        if(n1==0 || n2==0){ continue; }
        double spin_isobar = array_chain[c].intermediate.spin;
        int idx_isobar = array_chain[c].idx_isobar;
        for(int i1=0;i1<n1;i1++){
            for(int i2=0;i2<n2;i2++){
                double lam[3] = {0.0,0.0,0.0};
                int iOuter = 0;
                for(double lam1=-spin_dau[0];lam1<=spin_dau[0];lam1++){
                    for(double lam2=-spin_dau[1];lam2<=spin_dau[1];lam2++){
                        for(double lam3=-spin_dau[2];lam3<=spin_dau[2];lam3++){
                            lam[0] = lam1; lam[1] = lam2; lam[2] = lam3;
                            if(idx_sec==1 && lam1!=spin_dau[0]){continue;}
                            if(idx_sec==2 && lam2!=spin_dau[1]){continue;}
                            if(idx_sec==3 && lam3!=spin_dau[2]){continue;}

                            DeviceComplex out_lam[10];
                            for(int iUsed=0;iUsed<nLam_used;iUsed++){ out_lam[iUsed] = DeviceComplex(0.0,0.0); }

                            if(idx_sec==-1){
                                DeviceComplex B[10];
                                ComputeGeometryForPair(dpd,spin_mom,spin_isobar,nu0,lam,spin_dau,nNu,idx_isobar,&(array_chain[c]),chain_geom[c],i1,i2,B);
                                for(int iUsed=0;iUsed<nLam_used;iUsed++){
                                    for(int iNu=0;iNu<nNu;iNu++){ out_lam[iUsed] = out_lam[iUsed] + wD[iUsed][iNu]*B[iNu]; }
                                }
                            }
                            else{
                                for(double lam_sec=-spin_dau[idx_sec-1];lam_sec<=spin_dau[idx_sec-1];lam_sec++){
                                    lam[idx_sec-1] = lam_sec;
                                    DeviceComplex B[10];
                                    ComputeGeometryForPair(dpd,spin_mom,spin_isobar,nu0,lam,spin_dau,nNu,idx_isobar,&(array_chain[c]),chain_geom[c],i1,i2,B);
                                    DeviceComplex sec_decay = Amp_Secondary_Decay(evt,lam_sec,type_sec);
                                    for(int iUsed=0;iUsed<nLam_used;iUsed++){
                                        DeviceComplex tmp(0.0,0.0);
                                        for(int iNu=0;iNu<nNu;iNu++){ tmp = tmp + wD[iUsed][iNu]*B[iNu]; }
                                        out_lam[iUsed] = out_lam[iUsed] + sec_decay*tmp;
                                    }
                                }
                            }

                            for(int iUsed=0;iUsed<nLam_used;iUsed++){
                                int offset = ((pair*nOuter + iOuter)*nLam_used + iUsed);
                                geom_out[(size_t)offset*nevent + event_idx] = out_lam[iUsed];
                            }
                            iOuter++;
                        }
                    }
                }
                pair++;
            }
        }
    }
}

__device__ double Amplitude::SumOverLam(Event* evt, const DeviceComplex* geom, const DeviceComplex* pair_coeff, int nevent, int event_idx){
    int nLam = int(2*spin_mom+1);
    int nOuter = 1;
    for(int i=0;i<3;i++){
        if(idx_sec == i+1){ continue; }
        nOuter *= int(2*spin_dau[i]+1);
    }

    //Every chain has one lineshape for this event, independent of the
    //helicity configuration and of the LS pair.
    DeviceComplex lineshape[20];
    for(int c=0;c<nchain;c++){
        int idx_isobar = array_chain[c].idx_isobar;
        double sqrt_s(0.0);
        if(idx_isobar==1){sqrt_s = sqrt(evt->_sigma1);}
        if(idx_isobar==2){sqrt_s = sqrt(evt->_sigma2);}
        if(idx_isobar==3){sqrt_s = sqrt(evt->sigma3_func());}
        lineshape[c] = array_chain[c].intermediate.dynamic.eval(sqrt_s,evt,idx_isobar);
    }

    DeviceComplex Lam_sum(0.0);
    for(int iOuter=0;iOuter<nOuter;iOuter++){
        DeviceComplex A[10];
        for(int iLam=0;iLam<nLam;iLam++){ A[iLam] = DeviceComplex(0.0,0.0); }

        int pair = 0;
        for(int c=0;c<nchain;c++){
            int n1 = array_chain[c].N1_LS;
            int n2 = array_chain[c].N2_LS;
            if(n1==0 || n2==0){ continue; }

            for(int i1=0;i1<n1;i1++){
                for(int i2=0;i2<n2;i2++){
                    DeviceComplex fc = lineshape[c]*pair_coeff[pair];
                    for(int iUsed=0;iUsed<nLam_used;iUsed++){
                        int iLam = lam_used[iUsed];
                        int offset = ((pair*nOuter + iOuter)*nLam_used + iUsed);
                        A[iLam] = A[iLam] + fc*geom[(size_t)offset*nevent + event_idx];
                    }
                    pair++;
                }
            }
        }

        //Different outer final-state helicity configurations are orthogonal:
        //apply the SDM to this configuration before adding the next one.
        for(int iLam=0;iLam<nLam;iLam++){
            for(int iLamp=0;iLamp<nLam;iLamp++){
                double sdm = Spin_Density_Matrix[iLam*nLam+iLamp];
                if(sdm==0){continue;}
                if(iLam==iLamp){Lam_sum = Lam_sum + A[iLam].rho2()*sdm;}
                else{Lam_sum = Lam_sum + (A[iLam]*A[iLamp].conjugate())*sdm;}
            }
        }
    }
    return Lam_sum.real;
}
