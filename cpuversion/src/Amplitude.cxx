//The overall amplitude based on DPD and sum over the decay chains
#include "../include/Amplitude.h"

DeviceComplex Amplitude::SumDecayChain(Event* evt, double nu, double lam[3]){
    DPD DPD_obj(myQ0);
    DeviceComplex DPD_sum(0.0,0.0);
    for(int idx_chain=0;idx_chain<nchain;idx_chain++){
        double spin_isobar = array_chain[idx_chain].intermediate.spin;
        int idx_isobar = array_chain[idx_chain].idx_isobar;
        double sqrt_s(0.0);
        if(idx_isobar==1){sqrt_s = sqrt(evt->_sigma1);}
        if(idx_isobar==2){sqrt_s = sqrt(evt->_sigma2);}
        if(idx_isobar==3){sqrt_s = sqrt(evt->sigma3_func());}

        DPD_sum = DPD_sum + DPD_obj.Dalita_plot_function(spin_mom,spin_isobar,nu,lam,spin_dau,evt,idx_isobar,&(array_chain[idx_chain]))
        *(array_chain[idx_chain].intermediate.dynamic.eval(sqrt_s,evt,idx_isobar));
    }

    return DPD_sum;
}

DeviceComplex Amplitude::SumOverNu(Event* evt, double Lamb, double lam[3]){
    DPD DPD_obj(myQ0);
    DeviceComplex Nu_sum(0.0);
    for(double nu=-spin_mom;nu<=spin_mom;nu++){
        DeviceComplex wignerD = (DPD_obj.Wigner_bigD(spin_mom,Lamb,nu,evt->_alpha,evt->_beta,evt->_gamma)).conjugate();
        Nu_sum = Nu_sum + wignerD*SumDecayChain(evt,nu,lam);
    }
    return Nu_sum;
}

DeviceComplex Amplitude::Amp_Secondary_Decay(Event* evt, double lam, int type){
    DPD DPD_obj(myQ0);
    //Vpp vertex
    if(type==0){
        return (DPD_obj.Wigner_bigD(1,lam,0,evt->_second_phi,evt->_second_theta,0)).conjugate();
    }
    return 1;
}

DeviceComplex Amplitude::SumSecondary(Event* evt, double Lamb, double lam[3]){

    if(idx_sec==-1){return SumOverNu(evt,Lamb,lam);}

    DeviceComplex lam_sec_sum(0.0);
    for(double lam_sec=-spin_dau[idx_sec-1];lam_sec<=spin_dau[idx_sec-1];lam_sec++){
        lam[idx_sec-1] = lam_sec;
        DeviceComplex sec_decay(1,0);
        sec_decay = Amp_Secondary_Decay(evt,lam_sec,type_sec);
        lam_sec_sum = lam_sec_sum + SumOverNu(evt,Lamb,lam)*sec_decay;
    }
    return lam_sec_sum;
}

DeviceComplex Amplitude::SumOverlam(Event* evt, double Lamb, double Lambp){
    DeviceComplex lam_sum(0.0);
    double lam[3] = {0.0};

    for(double lam1=-spin_dau[0];lam1<=spin_dau[0];lam1++){
        for(double lam2=-spin_dau[1];lam2<=spin_dau[1];lam2++){
            for(double lam3=-spin_dau[2];lam3<=spin_dau[2];lam3++){
                lam[0] = lam1; lam[1] = lam2; lam[2] = lam3;
                if(idx_sec==1 && lam1!=spin_dau[0]){continue;}
                if(idx_sec==2 && lam2!=spin_dau[1]){continue;}
                if(idx_sec==3 && lam3!=spin_dau[2]){continue;}

                if(Lambp==Lamb){lam_sum = lam_sum + ((SumSecondary(evt,Lamb,lam)).rho2());}
                else{lam_sum = lam_sum + (SumSecondary(evt,Lamb,lam))*((SumSecondary(evt,Lambp,lam)).conjugate());}
            }
        }
    }
    return lam_sum;
}

//Original per-helicity-configuration SDM sum, kept as a reference.
double Amplitude::SumOverLamLegacy(Event* evt){
    DeviceComplex Lam_sum(0.0);
    for(double Lam=-spin_mom;Lam<=spin_mom;Lam++){
        for(double Lamp=-spin_mom;Lamp<=spin_mom;Lamp++){
            int idx_Lam = int(Lam+spin_mom);
            int idx_Lamp = int(Lamp+spin_mom);
            int idx_matrix = int(idx_Lam*(2*spin_mom+1)+idx_Lamp);
            if(Spin_Density_Matrix[idx_matrix]==0){continue;}
            Lam_sum = Lam_sum + SumOverlam(evt,Lam,Lamp)*Spin_Density_Matrix[idx_matrix];
        }
    }
    if(Lam_sum.imag>1E-5){std::cout<<Lam_sum.imag<<endl;}
    return Lam_sum.real;
}

void Amplitude::SumDecayChainAllNu(Event* evt, double lam[3], const ChainPrecomp* pre, DeviceComplex* B, int nNu){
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

//Fast path: cache everything that is independent of the helicity indices and
//of the chain.  For each outer final-state helicity configuration, build its
//A[Lam] and apply the spin-density matrix; different outer helicity
//configurations are orthogonal final states and must not be summed coherently.
double Amplitude::SumOverLam(Event* evt){
    int nLam = int(2*spin_mom+1);

    //Only Lam values that appear in a non-zero SDM entry are needed.
    bool used[10] = {false};
    int nUsed = 0;
    for(int iLam=0;iLam<nLam;iLam++){
        for(int iLamp=0;iLamp<nLam;iLamp++){
            if(Spin_Density_Matrix[iLam*nLam+iLamp]!=0){
                used[iLam] = true;
                used[iLamp] = true;
            }
        }
    }
    int lam_used[10];
    for(int iLam=0;iLam<nLam;iLam++){
        if(used[iLam]){ lam_used[nUsed] = iLam; nUsed++; }
    }
    if(nUsed==0){
        nUsed = nLam;
        for(int iLam=0;iLam<nLam;iLam++){ lam_used[iLam] = iLam; }
    }

    //Geometry depends on the event and on idx_isobar, not on the chain or on
    //the helicity indices.  Compute it once per idx_isobar.
    ChainPrecomp geom[4];
    for(int idx_isobar=1;idx_isobar<=3;idx_isobar++){
        geom[idx_isobar].theta1_k = evt->alignment_angle_func(idx_isobar);
        geom[idx_isobar].theta2_ij = evt->scatter_angle_func(idx_isobar);
        geom[idx_isobar].mom1_k = evt->break_mom1_func(idx_isobar);
        geom[idx_isobar].mom2_k = evt->break_mom2_func(idx_isobar);
        geom[idx_isobar].xi1_k = evt->wrotation_angle_func(1,idx_isobar);
        geom[idx_isobar].xi2_k = evt->wrotation_angle_func(2,idx_isobar);
        geom[idx_isobar].xi3_k = evt->wrotation_angle_func(3,idx_isobar);
    }

    //The lineshape is chain/event dependent, not helicity dependent.
    ChainPrecomp pre[20];
    for(int idx_chain=0;idx_chain<nchain;idx_chain++){
        int idx_isobar = array_chain[idx_chain].idx_isobar;
        double sqrt_s(0.0);
        if(idx_isobar==1){sqrt_s = sqrt(evt->_sigma1);}
        if(idx_isobar==2){sqrt_s = sqrt(evt->_sigma2);}
        if(idx_isobar==3){sqrt_s = sqrt(evt->sigma3_func());}

        pre[idx_chain] = geom[idx_isobar];
        pre[idx_chain].lineshape = array_chain[idx_chain].intermediate.dynamic.eval(sqrt_s,evt,idx_isobar);
    }

    DPD DPD_obj(myQ0);
    DeviceComplex wD[10][10];
    for(int iUsed=0;iUsed<nUsed;iUsed++){
        int iLam = lam_used[iUsed];
        double Lam = -spin_mom + iLam;
        for(int iNu=0;iNu<nLam;iNu++){
            double nu = -spin_mom + iNu;
            wD[iUsed][iNu] = (DPD_obj.Wigner_bigD(spin_mom,Lam,nu,evt->_alpha,evt->_beta,evt->_gamma)).conjugate();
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

                DeviceComplex A[10];
                for(int iLam=0;iLam<nLam;iLam++){ A[iLam] = DeviceComplex(0.0,0.0); }

                if(idx_sec==-1){
                    DeviceComplex B[10];
                    SumDecayChainAllNu(evt,lam,pre,B,nLam);
                    for(int iUsed=0;iUsed<nUsed;iUsed++){
                        int iLam = lam_used[iUsed];
                        DeviceComplex tmp(0.0,0.0);
                        for(int iNu=0;iNu<nLam;iNu++){ tmp = tmp + wD[iUsed][iNu]*B[iNu]; }
                        A[iLam] = A[iLam] + tmp;
                    }
                }
                else{
                    for(double lam_sec=-spin_dau[idx_sec-1];lam_sec<=spin_dau[idx_sec-1];lam_sec++){
                        lam[idx_sec-1] = lam_sec;
                        DeviceComplex B[10];
                        SumDecayChainAllNu(evt,lam,pre,B,nLam);
                        DeviceComplex sec_decay = Amp_Secondary_Decay(evt,lam_sec,type_sec);
                        for(int iUsed=0;iUsed<nUsed;iUsed++){
                            int iLam = lam_used[iUsed];
                            DeviceComplex tmp(0.0,0.0);
                            for(int iNu=0;iNu<nLam;iNu++){ tmp = tmp + wD[iUsed][iNu]*B[iNu]; }
                            A[iLam] = A[iLam] + sec_decay*tmp;
                        }
                    }
                }

                for(int iLam=0;iLam<nLam;iLam++){
                    for(int iLamp=0;iLamp<nLam;iLamp++){
                        double sdm = Spin_Density_Matrix[iLam*nLam+iLamp];
                        if(sdm==0){continue;}
                        if(iLam==iLamp){ Lam_sum = Lam_sum + A[iLam].rho2()*sdm; }
                        else{ Lam_sum = Lam_sum + (A[iLam]*A[iLamp].conjugate())*sdm; }
                    }
                }
            }
        }
    }
    return Lam_sum.real;
}

//Evaluate the total amplitude and every chain-pair component in one event
//pass.  This is used by the CPU sampling output, where the old code called
//CalPDFComponent() once per chain pair and therefore recomputed the full
//amplitude for every component.
void Amplitude::SumOverLamAll(Event* evt, double& total, double comp[20][20]){
    int nLam = int(2*spin_mom+1);

    bool used[10] = {false};
    int nUsed = 0;
    for(int iLam=0;iLam<nLam;iLam++){
        for(int iLamp=0;iLamp<nLam;iLamp++){
            if(Spin_Density_Matrix[iLam*nLam+iLamp]!=0){
                used[iLam] = true;
                used[iLamp] = true;
            }
        }
    }
    int lam_used[10];
    for(int iLam=0;iLam<nLam;iLam++){
        if(used[iLam]){ lam_used[nUsed] = iLam; nUsed++; }
    }
    if(nUsed==0){
        nUsed = nLam;
        for(int iLam=0;iLam<nLam;iLam++){ lam_used[iLam] = iLam; }
    }

    ChainPrecomp geom[4];
    for(int idx_isobar=1;idx_isobar<=3;idx_isobar++){
        geom[idx_isobar].theta1_k = evt->alignment_angle_func(idx_isobar);
        geom[idx_isobar].theta2_ij = evt->scatter_angle_func(idx_isobar);
        geom[idx_isobar].mom1_k = evt->break_mom1_func(idx_isobar);
        geom[idx_isobar].mom2_k = evt->break_mom2_func(idx_isobar);
        geom[idx_isobar].xi1_k = evt->wrotation_angle_func(1,idx_isobar);
        geom[idx_isobar].xi2_k = evt->wrotation_angle_func(2,idx_isobar);
        geom[idx_isobar].xi3_k = evt->wrotation_angle_func(3,idx_isobar);
    }

    ChainPrecomp pre[20];
    for(int idx_chain=0;idx_chain<nchain;idx_chain++){
        int idx_isobar = array_chain[idx_chain].idx_isobar;
        double sqrt_s(0.0);
        if(idx_isobar==1){sqrt_s = sqrt(evt->_sigma1);}
        if(idx_isobar==2){sqrt_s = sqrt(evt->_sigma2);}
        if(idx_isobar==3){sqrt_s = sqrt(evt->sigma3_func());}
        pre[idx_chain] = geom[idx_isobar];
        pre[idx_chain].lineshape = array_chain[idx_chain].intermediate.dynamic.eval(sqrt_s,evt,idx_isobar);
    }

    DPD DPD_obj(myQ0);
    DeviceComplex wD[10][10];
    for(int iUsed=0;iUsed<nUsed;iUsed++){
        int iLam = lam_used[iUsed];
        double Lam = -spin_mom + iLam;
        for(int iNu=0;iNu<nLam;iNu++){
            double nu = -spin_mom + iNu;
            wD[iUsed][iNu] = (DPD_obj.Wigner_bigD(spin_mom,Lam,nu,evt->_alpha,evt->_beta,evt->_gamma)).conjugate();
        }
    }

    for(int a=0;a<20;a++){
        for(int b=0;b<20;b++){ comp[a][b] = 0.0; }
    }
    total = 0.0;

    auto contract = [&](const DeviceComplex* A) -> double {
        DeviceComplex sum(0.0,0.0);
        for(int iLam=0;iLam<nLam;iLam++){
            for(int iLamp=0;iLamp<nLam;iLamp++){
                double sdm = Spin_Density_Matrix[iLam*nLam+iLamp];
                if(sdm==0){continue;}
                if(iLam==iLamp){ sum = sum + A[iLam].rho2()*sdm; }
                else{ sum = sum + (A[iLam]*A[iLamp].conjugate())*sdm; }
            }
        }
        return sum.real;
    };

    DeviceComplex Achain[20][10];
    auto add_chain = [&](int idx_chain, double* lam, DeviceComplex scale){
        int idx_isobar = array_chain[idx_chain].idx_isobar;
        double spin_isobar = array_chain[idx_chain].intermediate.spin;
        DeviceComplex B[10];
        for(int iNu=0;iNu<nLam;iNu++){
            double nu = -spin_mom + iNu;
            B[iNu] = DPD_obj.Dalita_plot_function(spin_mom,spin_isobar,nu,lam,spin_dau,evt,idx_isobar,&(array_chain[idx_chain]),pre[idx_chain])
            * pre[idx_chain].lineshape;
        }
        for(int iUsed=0;iUsed<nUsed;iUsed++){
            int iLam = lam_used[iUsed];
            DeviceComplex tmp(0.0,0.0);
            for(int iNu=0;iNu<nLam;iNu++){ tmp = tmp + wD[iUsed][iNu]*B[iNu]; }
            Achain[idx_chain][iLam] = Achain[idx_chain][iLam] + scale*tmp;
        }
    };

    double lam[3] = {0.0,0.0,0.0};
    for(double lam1=-spin_dau[0];lam1<=spin_dau[0];lam1++){
        for(double lam2=-spin_dau[1];lam2<=spin_dau[1];lam2++){
            for(double lam3=-spin_dau[2];lam3<=spin_dau[2];lam3++){
                lam[0] = lam1; lam[1] = lam2; lam[2] = lam3;
                if(idx_sec==1 && lam1!=spin_dau[0]){continue;}
                if(idx_sec==2 && lam2!=spin_dau[1]){continue;}
                if(idx_sec==3 && lam3!=spin_dau[2]){continue;}

                for(int c=0;c<nchain;c++){
                    for(int iLam=0;iLam<nLam;iLam++){
                        Achain[c][iLam] = DeviceComplex(0.0,0.0);
                    }
                }

                if(idx_sec==-1){
                    for(int c=0;c<nchain;c++){
                        if(array_chain[c].N1_LS==0 || array_chain[c].N2_LS==0){continue;}
                        add_chain(c,lam,DeviceComplex(1.0,0.0));
                    }
                }
                else{
                    for(double lam_sec=-spin_dau[idx_sec-1];lam_sec<=spin_dau[idx_sec-1];lam_sec++){
                        lam[idx_sec-1] = lam_sec;
                        DeviceComplex sec_decay = Amp_Secondary_Decay(evt,lam_sec,type_sec);
                        for(int c=0;c<nchain;c++){
                            if(array_chain[c].N1_LS==0 || array_chain[c].N2_LS==0){continue;}
                            add_chain(c,lam,sec_decay);
                        }
                    }
                }

                DeviceComplex Atot[10];
                for(int iLam=0;iLam<nLam;iLam++){ Atot[iLam] = DeviceComplex(0.0,0.0); }
                for(int c=0;c<nchain;c++){
                    for(int iLam=0;iLam<nLam;iLam++){
                        Atot[iLam] = Atot[iLam] + Achain[c][iLam];
                    }
                }
                total = total + contract(Atot);

                for(int a=0;a<nchain;a++){
                    for(int b=a;b<nchain;b++){
                        DeviceComplex Aab[10];
                        for(int iLam=0;iLam<nLam;iLam++){
                            if(a==b){ Aab[iLam] = Achain[a][iLam]; }
                            else{ Aab[iLam] = Achain[a][iLam] + Achain[b][iLam]; }
                        }
                        comp[a][b] = comp[a][b] + contract(Aab);
                    }
                }
            }
        }
    }
}
