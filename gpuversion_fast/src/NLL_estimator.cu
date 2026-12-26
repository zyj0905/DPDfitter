//Load the BKG file
#include "../include/NLL_estimator.h"
#include <cstdio>

//Precompute the parameter-independent geometry tensor for all events.
__global__ void geometry_kernel(Amplitude* amb_obj, Event* evt_arr, DeviceComplex* geom, int Ntot) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if(index<Ntot){
        amb_obj->PrecomputeGeometry(&evt_arr[index], geom, Ntot, index);
    }
}

//Fast amplitude kernel. It reads the geometry tensor and applies the current
//LS coefficients and lineshapes.
__global__ void kernel(Amplitude* amb_obj, Event* evt_arr, const DeviceComplex* geom,
                       const DeviceComplex* pair_coeff, double* Device_Amp2,
                       int Ntot, int nevent) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if(index<Ntot){
        Device_Amp2[index] = amb_obj->SumOverLam(&evt_arr[index], geom, pair_coeff, nevent, index);
    }
}

//Sum one value per thread in a 256-thread block.
__device__ double block_sum(double value){
    int tid = threadIdx.x;
    __shared__ double sdata[256];
    sdata[tid] = value;
    __syncthreads();
    for(int s=blockDim.x/2; s>0; s>>=1){
        if(tid<s){ sdata[tid] += sdata[tid+s]; }
        __syncthreads();
    }
    return sdata[0];
}

//Each reduction kernel writes one partial sum per block. The partial sums are
//combined by finalize_sum_kernel.
__global__ void reduce_amp2_kernel(const double* amp2, int n, double* partials){
    int tid = threadIdx.x;
    double sum = 0.0;
    for(int i=blockIdx.x*blockDim.x + tid; i<n; i+=blockDim.x*gridDim.x){ sum += amp2[i]; }
    double total = block_sum(sum);
    if(tid==0){ partials[blockIdx.x] = total; }
}

//mode 0: sum log(Amp2/norm)                       (DATA, nFit)
//mode 1: sum -bgweight*log(Amp2/norm)             (BKG, nFit)
//mode 2: sum log((1-bg_ratio)*Amp2/norm
//              + bg_ratio*bgweight/norm_bg)       (DATA, cFit)
__global__ void reduce_term_kernel(const double* amp2, int n, const double* norm_dev, Event* evt_arr, int mode, double bg_ratio, double norm_bg, double* partials){
    int tid = threadIdx.x;
    double sum = 0.0;
    double norm = norm_dev[0];
    for(int i=blockIdx.x*blockDim.x + tid; i<n; i+=blockDim.x*gridDim.x){
        if(mode==0){
            sum += log(amp2[i]/norm);
        }
        else if(mode==1){
            sum += -evt_arr[i]._bgweight * log(amp2[i]/norm);
        }
        else if(mode==2){
            double w = evt_arr[i]._bgweight;
            double P_sig = (1.0-bg_ratio)*amp2[i]/norm;
            double P_bkg = bg_ratio*w/norm_bg;
            sum += log(P_sig + P_bkg);
        }
    }
    double total = block_sum(sum);
    if(tid==0){ partials[blockIdx.x] = total; }
}

//Add the block partial sums to out[0]. If add==0, the old value is replaced.
__global__ void finalize_sum_kernel(const double* partials, int n, double* out, double scale, int add){
    int tid = threadIdx.x;
    double sum = 0.0;
    for(int i=tid; i<n; i+=blockDim.x){ sum += partials[i]; }
    double total = block_sum(sum);
    if(tid==0){
        double value = total*scale;
        if(add){ out[0] = out[0] + value; }
        else{ out[0] = value; }
    }
}

void NLL_estimator::Load_file(int file_type, TString file_name, TString chain_name, TString p4_1_name, TString p4_2_name, TString p4_3_name){

    TChain *chain = new TChain(chain_name);
    chain->Add(file_name);

    int Ntot = chain->GetEntries();
    if(file_type==0){ evt_dt = Ntot; array_evt_dt = new Event[Ntot];}
    if(file_type==1){ evt_bg = Ntot; array_evt_bg = new Event[Ntot];}
    if(file_type==2){ evt_mc = Ntot; array_evt_mc = new Event[Ntot];}


    TLorentzVector T4_1,T4_2,T4_3,T4_sec_1,T4_sec_2;
    double p4_1[4],p4_2[4],p4_3[4];
    chain->SetBranchAddress(p4_1_name,&p4_1);
    chain->SetBranchAddress(p4_2_name,&p4_2);
    chain->SetBranchAddress(p4_3_name,&p4_3);
    double p4_sec1[4], p4_sec2[4];
    if(with_sec==true){
        chain->SetBranchAddress(p4_dau1_name_sec,&p4_sec1);
        chain->SetBranchAddress(p4_dau2_name_sec,&p4_sec2);
    }
    double PDF_bg;
    //cFit
    if(fit_type==1 && file_type!=1){
        chain->SetBranchAddress(PDF_bg_name,&PDF_bg);
    }
    //nFit
    if(fit_type==0 && file_type==1){
        chain->SetBranchAddress(PDF_bg_name,&PDF_bg);
    }

    int counter = 0;

    for(int j=0;j<Ntot;j++ ){
        chain->GetEntry(j);

        double bgweight = 1;
        //cFit
        if(fit_type==1 && file_type!=1){bgweight = PDF_bg;}
        if(fit_type==1 && file_type==2){Normalization_factor_bg = Normalization_factor_bg + bgweight/Ntot;}
        //nFit
        if(fit_type==0 && file_type==1){bgweight = PDF_bg;}

        T4_1.SetPxPyPzE(p4_1[0],p4_1[1],p4_1[2],p4_1[3]);
        T4_2.SetPxPyPzE(p4_2[0],p4_2[1],p4_2[2],p4_2[3]);
        T4_3.SetPxPyPzE(p4_3[0],p4_3[1],p4_3[2],p4_3[3]);
        if(with_sec==true){
            T4_sec_1.SetPxPyPzE(p4_sec1[0],p4_sec1[1],p4_sec1[2],p4_sec1[3]);
            T4_sec_2.SetPxPyPzE(p4_sec2[0],p4_sec2[1],p4_sec2[2],p4_sec2[3]);
        }

        double sigma1 = pow((T4_2+T4_3).M(),2.0);
        double sigma2 = pow((T4_1+T4_3).M(),2.0);

        double mass2_mom0 = pow((T4_1+T4_2+T4_3).M(),2.0);
        double mass2_dau1 = pow((T4_1).M(),2.0);
        double mass2_dau2 = pow((T4_2).M(),2.0);
        double mass2_dau3 = pow((T4_3).M(),2.0);

        TVector3 boostVector = -(T4_1+T4_2+T4_3).BoostVector();
        T4_1.Boost(boostVector);
        T4_2.Boost(boostVector);
        T4_3.Boost(boostVector);
        if(with_sec==true){T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);}

        double alpha = (-T4_1).Phi();
        double beta = (-T4_1).Theta();
        
        T4_1.RotateZ(-alpha); T4_2.RotateZ(-alpha); T4_3.RotateZ(-alpha);
        T4_1.RotateY(-beta); T4_2.RotateY(-beta); T4_3.RotateY(-beta);
        if(with_sec){
            T4_sec_1.RotateZ(-alpha); T4_sec_2.RotateZ(-alpha);
            T4_sec_1.RotateY(-beta); T4_sec_2.RotateY(-beta);
        }
        double gamma = T4_2.Phi();
        T4_1.RotateZ(-gamma); T4_2.RotateZ(-gamma); T4_3.RotateZ(-gamma);
        if(with_sec){T4_sec_1.RotateZ(-gamma); T4_sec_2.RotateZ(-gamma);}

        //Create Event
        Event evt;
        evt._alpha = alpha; evt._beta = beta; evt._gamma = gamma;
        evt._sigma1 = sigma1; evt._sigma2 = sigma2;
        evt._mass2_mom0 = mass2_mom0; evt._mass2_dau1 = mass2_dau1; evt._mass2_dau2 = mass2_dau2; evt._mass2_dau3 = mass2_dau3; 
        evt._bgweight = bgweight;
        double phi_sec = 0.0; double theta_sec = 0.0;

        if(with_sec){
            int idx_sec = amp_obj->idx_sec;

            double theta_to_Z = 0.0;
            theta_to_Z = (T4_sec_1+T4_sec_2).Theta();
            if(idx_sec==3) theta_to_Z = -1*theta_to_Z;
            T4_1.RotateY(-theta_to_Z); T4_2.RotateY(-theta_to_Z); T4_3.RotateY(-theta_to_Z);
            T4_sec_1.RotateY(-theta_to_Z); T4_sec_2.RotateY(-theta_to_Z);

            boostVector = -(T4_sec_1+T4_sec_2).BoostVector();
            T4_1.Boost(boostVector); T4_2.Boost(boostVector); T4_3.Boost(boostVector);
            T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
            phi_sec = T4_sec_1.Phi();
            theta_sec = T4_sec_1.Theta();
        }

        evt._second_phi = phi_sec;
        evt._second_theta = theta_sec;

        if(file_type==0){ array_evt_dt[counter] = evt;}
        if(file_type==1){ array_evt_bg[counter] = evt;}
        if(file_type==2){ array_evt_mc[counter] = evt;}

        counter++;
    }

    if(file_type==0){ std::cout<<"DATA sample loaded! Number:"<<counter<<endl;}
    if(file_type==1){ std::cout<<"BKG sample loaded! Number: "<<counter<<endl;}
    if(file_type==2){ std::cout<<"MC sample loaded! Number:  "<<counter<<endl;}

    delete chain;
}

LSCoeff_par* NLL_estimator::Search_LSCoeff_par(int type_ls, int m_idx_chain, int m_idx_LS, LSCoeff_par* m_LSCoeffpar_list){
    int n_Cpar(0);
    if(type_ls==1) n_Cpar = amp_obj->Get_total_LS1coeff_par();
    if(type_ls==2) n_Cpar = amp_obj->Get_total_LS2coeff_par();
    for(int idx_Cpar=0;idx_Cpar<n_Cpar;idx_Cpar++){
        int idx_chain = m_LSCoeffpar_list[idx_Cpar].idx_chain;
        int idx_LS = m_LSCoeffpar_list[idx_Cpar].idx_LS;
        if(m_idx_chain==idx_chain && m_idx_LS == idx_LS){return &m_LSCoeffpar_list[idx_Cpar];}
    }
    LSCoeff_par* myvoid(nullptr);
    return myvoid;
}

Reson_par* NLL_estimator::Search_Reson_par(int m_idx_chain, int m_idx_dynamic_par, Reson_par* m_Respar_list){
    int n_Rpar = amp_obj->Get_total_dynamic_par();
    for(int idx_Rpar=0;idx_Rpar<n_Rpar;idx_Rpar++){
        int idx_chain = m_Respar_list[idx_Rpar].idx_chain;
        int idx_dynamic_par = m_Respar_list[idx_Rpar].idx_dynamic_par;
        if(m_idx_chain==idx_chain && m_idx_dynamic_par == idx_dynamic_par){return &m_Respar_list[idx_Rpar];}
    }
    Reson_par* myvoid(nullptr);
    return myvoid;
}

Para* NLL_estimator::Search_idx_minuit(int m_idx_minuit, bool& isfind){
    for(int idx_par=0;idx_par<N_totpar;idx_par++){
        //Resonance parameter
        for(int idx_rpar=0;idx_rpar<N_Respar;idx_rpar++){
            if(Respar_list[idx_rpar].par.idx_minuit==m_idx_minuit){
                isfind = true;
                return &(Respar_list[idx_rpar].par);
            }
        }
        //Coupling coeff of LS1
        for(int idx_cpar=0;idx_cpar<N1_LSCoeff;idx_cpar++){
            if(LS1Coeffpar_list[idx_cpar].par_rho.idx_minuit==m_idx_minuit){
                isfind = true;
                return &(LS1Coeffpar_list[idx_cpar].par_rho);
            }
            if(LS1Coeffpar_list[idx_cpar].par_phi.idx_minuit==m_idx_minuit){
                isfind = true;
                return &(LS1Coeffpar_list[idx_cpar].par_phi);
            }
        }
        //Coupling coeff of LS2
        for(int idx_cpar=0;idx_cpar<N2_LSCoeff;idx_cpar++){
            if(LS2Coeffpar_list[idx_cpar].par_rho.idx_minuit==m_idx_minuit){
                isfind = true;
                return &(LS2Coeffpar_list[idx_cpar].par_rho);
            }
            if(LS2Coeffpar_list[idx_cpar].par_phi.idx_minuit==m_idx_minuit){
                isfind = true;
                return &(LS2Coeffpar_list[idx_cpar].par_phi);
            }
        }
    }
    Para* myvoid(nullptr);
    return myvoid;
}

Para* NLL_estimator::Search_par_name(string m_name, bool& isfind){
    for(int idx_par=0;idx_par<N_totpar;idx_par++){
        //Resonance parameter
        for(int idx_rpar=0;idx_rpar<N_Respar;idx_rpar++){
            if(Respar_list[idx_rpar].par.para_name==m_name){
                isfind = true;
                return &(Respar_list[idx_rpar].par);
            }
        }
        //Coupling coeff of LS1
        for(int idx_cpar=0;idx_cpar<N1_LSCoeff;idx_cpar++){
            if(LS1Coeffpar_list[idx_cpar].par_rho.para_name==m_name){
                isfind = true;
                return &(LS1Coeffpar_list[idx_cpar].par_rho);
            }
            if(LS1Coeffpar_list[idx_cpar].par_phi.para_name==m_name){
                isfind = true;
                return &(LS1Coeffpar_list[idx_cpar].par_phi);
            }
        }
        //Coupling coeff of LS2
        for(int idx_cpar=0;idx_cpar<N2_LSCoeff;idx_cpar++){
            if(LS2Coeffpar_list[idx_cpar].par_rho.para_name==m_name){
                isfind = true;
                return &(LS2Coeffpar_list[idx_cpar].par_rho);
            }
            if(LS2Coeffpar_list[idx_cpar].par_phi.para_name==m_name){
                isfind = true;
                return &(LS2Coeffpar_list[idx_cpar].par_phi);
            }
        }
    }
    Para* myvoid(nullptr);
    return myvoid;
}

void NLL_estimator::Update_Paras(){

    int n_Cpar1 = amp_obj->Get_total_LS1coeff_par();
    int n_Cpar2 = amp_obj->Get_total_LS2coeff_par();
    int n_Rpar = amp_obj->Get_total_dynamic_par();

    for(int idx_Cpar=0;idx_Cpar<n_Cpar1;idx_Cpar++){
        int idx_chain = LS1Coeffpar_list[idx_Cpar].idx_chain;
        int idx_LS = LS1Coeffpar_list[idx_Cpar].idx_LS;
        (amp_obj->array_chain[idx_chain]).rho1_coff[idx_LS] = LS1Coeffpar_list[idx_Cpar].par_rho.Get_Val();
        (amp_obj->array_chain[idx_chain]).phi1_coff[idx_LS] = LS1Coeffpar_list[idx_Cpar].par_phi.Get_Val();
    }

    for(int idx_Cpar=0;idx_Cpar<n_Cpar2;idx_Cpar++){
        int idx_chain = LS2Coeffpar_list[idx_Cpar].idx_chain;
        int idx_LS = LS2Coeffpar_list[idx_Cpar].idx_LS;
        (amp_obj->array_chain[idx_chain]).rho2_coff[idx_LS] = LS2Coeffpar_list[idx_Cpar].par_rho.Get_Val();
        (amp_obj->array_chain[idx_chain]).phi2_coff[idx_LS] = LS2Coeffpar_list[idx_Cpar].par_phi.Get_Val();
    }

    for(int idx_Rpar=0;idx_Rpar<n_Rpar;idx_Rpar++){
        int idx_chain = Respar_list[idx_Rpar].idx_chain;
        int idx_dynamic_par = Respar_list[idx_Rpar].idx_dynamic_par;
        (amp_obj->array_chain[idx_chain]).intermediate.dynamic.pars[idx_dynamic_par] = Respar_list[idx_Rpar].par.Get_Val();
    }
    Update_ampobj_device();
    Update_pair_coeff();
}

void NLL_estimator::Clear_LScoeff(){
    int n_Cpar1 = amp_obj->Get_total_LS1coeff_par();
    int n_Cpar2 = amp_obj->Get_total_LS2coeff_par();
    int n_Rpar = amp_obj->Get_total_dynamic_par();
    for(int i=0;i<n_Cpar1;i++){
        LS1Coeffpar_list[i].par_rho.Val = 0;
        LS1Coeffpar_list[i].par_phi.Val = 0;
        LS1Coeffpar_list[i].par_rho.is_fixed_to = false;
        LS1Coeffpar_list[i].par_phi.is_fixed_to = false;
    }
    for(int i=0;i<n_Cpar2;i++){
        LS2Coeffpar_list[i].par_rho.Val = 0;
        LS2Coeffpar_list[i].par_phi.Val = 0;
        LS2Coeffpar_list[i].par_rho.is_fixed_to = false;
        LS2Coeffpar_list[i].par_phi.is_fixed_to = false;
    }
    Update_Paras();
}

void NLL_estimator::Update_pair_coeff(){
    if(pair_coeff_device == nullptr || pair_coeff_host == nullptr){ return; }

    //The pair order must match PrecomputeGeometry:
    //chain order, then LS1, then LS2.
    int pair = 0;
    for(int c=0;c<amp_obj->nchain;c++){
        int n1 = amp_obj->array_chain[c].N1_LS;
        int n2 = amp_obj->array_chain[c].N2_LS;
        if(n1<=0 || n2<=0){ continue; }
        for(int i=0;i<n1;i++){
            double r1 = amp_obj->array_chain[c].rho1_coff[i];
            double p1 = amp_obj->array_chain[c].phi1_coff[i];
            double c1r = r1*cos(p1);
            double c1i = r1*sin(p1);
            for(int j=0;j<n2;j++){
                double r2 = amp_obj->array_chain[c].rho2_coff[j];
                double p2 = amp_obj->array_chain[c].phi2_coff[j];
                double c2r = r2*cos(p2);
                double c2i = r2*sin(p2);
                pair_coeff_host[2*pair]   = c1r*c2r - c1i*c2i;
                pair_coeff_host[2*pair+1] = c1r*c2i + c1i*c2r;
                pair++;
            }
        }
    }
    if(pair>0){
        CUDA_CHECK_ERROR(cudaMemcpy(pair_coeff_device, pair_coeff_host, (size_t)pair*2*sizeof(double), cudaMemcpyHostToDevice));
    }
}

void NLL_estimator::InitAmplitudeBuffers(){
    //The largest event sample determines the workspace size.
    int max_evt = evt_mc;
    if(evt_dt > max_evt){ max_evt = evt_dt; }
    if(evt_bg > max_evt){ max_evt = evt_bg; }
    if(evt_mcT > max_evt){ max_evt = evt_mcT; }

    CUDA_CHECK_ERROR(cudaFree(device_amp2));
    device_amp2 = nullptr;
    if(max_evt>0){
        CUDA_CHECK_ERROR(cudaMalloc(&device_amp2, (size_t)max_evt*sizeof(double)));
    }

    int max_blocks = (max_evt + 255)/256;
    CUDA_CHECK_ERROR(cudaFree(reduce_partials));
    reduce_partials = nullptr;
    CUDA_CHECK_ERROR(cudaFree(norm_device));
    norm_device = nullptr;
    CUDA_CHECK_ERROR(cudaFree(nll_device));
    nll_device = nullptr;
    if(max_blocks>0){
        CUDA_CHECK_ERROR(cudaMalloc(&reduce_partials, (size_t)max_blocks*sizeof(double)));
        CUDA_CHECK_ERROR(cudaMalloc(&norm_device, sizeof(double)));
        CUDA_CHECK_ERROR(cudaMalloc(&nll_device, sizeof(double)));
    }

    int N_pair = amp_obj->Get_total_LS_pairs();
    int nLam = amp_obj->nLam_used;
    int nOuter = amp_obj->Get_nOuter();
    if(N_pair<=0){
        printf("Error: no LS pair in the amplitude\n");
        return;
    }

    pair_coeff_host = new double[2*N_pair];
    CUDA_CHECK_ERROR(cudaMalloc(&pair_coeff_device, (size_t)N_pair*sizeof(DeviceComplex)));

    //Layout: [LS pair][outer helicity configuration][used Lam][event].
    size_t size_dt = (size_t)evt_dt * N_pair * nOuter * nLam * sizeof(DeviceComplex);
    size_t size_bg = (size_t)evt_bg * N_pair * nOuter * nLam * sizeof(DeviceComplex);
    size_t size_mc = (size_t)evt_mc * N_pair * nOuter * nLam * sizeof(DeviceComplex);
    CUDA_CHECK_ERROR(cudaMalloc(&geom_dt_device, size_dt));
    CUDA_CHECK_ERROR(cudaMalloc(&geom_bg_device, size_bg));
    CUDA_CHECK_ERROR(cudaMalloc(&geom_mc_device, size_mc));

    dim3 threads(256);
    if(evt_dt>0){
        dim3 blocks(evt_dt/256+1);
        geometry_kernel<<<blocks,threads>>>(amp_obj_device, array_device_evt_dt, geom_dt_device, evt_dt);
    }
    if(evt_bg>0){
        dim3 blocks(evt_bg/256+1);
        geometry_kernel<<<blocks,threads>>>(amp_obj_device, array_device_evt_bg, geom_bg_device, evt_bg);
    }
    if(evt_mc>0){
        dim3 blocks(evt_mc/256+1);
        geometry_kernel<<<blocks,threads>>>(amp_obj_device, array_device_evt_mc, geom_mc_device, evt_mc);
    }
    CUDA_CHECK_ERROR(cudaDeviceSynchronize());

    Update_pair_coeff();
    printf("Geometry tensor: N_pair=%d, nOuter=%d, Lam used=%d/%d, MC=%.1f MB, DATA=%.1f MB, BKG=%.1f MB\n",
           N_pair, nOuter, nLam, int(2*amp_obj->spin_mom+1),
           size_mc/1e6, size_dt/1e6, size_bg/1e6);
}

void NLL_estimator::CalPDFDevice(Event* evt_arr, int num_evt, double* Device_Amp2){
    const DeviceComplex* geom = nullptr;
    if(evt_arr == array_device_evt_mc){ geom = geom_mc_device; }
    else if(evt_arr == array_device_evt_dt){ geom = geom_dt_device; }
    else if(evt_arr == array_device_evt_bg){ geom = geom_bg_device; }

    dim3 threads(256);
    dim3 Blocks(num_evt / 256 + 1);
    kernel<<<Blocks, threads>>>(amp_obj_device,evt_arr,geom,pair_coeff_device,Device_Amp2,num_evt,num_evt);
}

void NLL_estimator::CalPDF(Event* evt_arr, int num_evt, double* amp2){
    CalPDFDevice(evt_arr, num_evt, device_amp2);
    CUDA_CHECK_ERROR(cudaDeviceSynchronize());
    CUDA_CHECK_ERROR(cudaMemcpy(amp2, device_amp2, num_evt*sizeof(double), cudaMemcpyDeviceToHost));
}

//MC integral gives the normalization factor.
void NLL_estimator::CalculateMCNormalization(){
    int blocks = (evt_mc + 255)/256;
    CalPDFDevice(array_device_evt_mc, evt_mc, device_amp2);
    reduce_amp2_kernel<<<blocks,256>>>(device_amp2, evt_mc, reduce_partials);
    finalize_sum_kernel<<<1,256>>>(reduce_partials, blocks, norm_device, 1.0/evt_mc, 0);
}

void NLL_estimator::CalPDFComponent(int idx_ch1, int idx_ch2, double *PDF){

    int n_Cpar1 = amp_obj->Get_total_LS1coeff_par();
    int n_Cpar2 = amp_obj->Get_total_LS2coeff_par();
    int n_Rpar = amp_obj->Get_total_dynamic_par();

    LSCoeff_par* LS1Coeffpar_list_backup = new LSCoeff_par[n_Cpar1];
    LSCoeff_par* LS2Coeffpar_list_backup = new LSCoeff_par[n_Cpar2];
    Reson_par* Respar_list_backup = new Reson_par[n_Rpar];

    for(int i=0;i<n_Cpar1;i++){
        LS1Coeffpar_list[i].par_phi.Save_Fix();
        LS1Coeffpar_list[i].par_rho.Save_Fix();
        LS1Coeffpar_list_backup[i] = LS1Coeffpar_list[i];
    }
    for(int i=0;i<n_Cpar2;i++){
        LS2Coeffpar_list[i].par_phi.Save_Fix();
        LS2Coeffpar_list[i].par_rho.Save_Fix();
        LS2Coeffpar_list_backup[i] = LS2Coeffpar_list[i];
    }
    for(int i=0;i<n_Rpar;i++){
        Respar_list[i].par.Save_Fix();
        Respar_list_backup[i] = Respar_list[i];
    }
    Clear_LScoeff();

    //Decay chain 1
    int nLS1_ch1 = amp_obj->array_chain[idx_ch1].N1_LS;
    int nLS2_ch1 = amp_obj->array_chain[idx_ch1].N2_LS;
    for(int idx_ch1_ls=0;idx_ch1_ls<nLS1_ch1;idx_ch1_ls++){
        Search_LSCoeff_par(1,idx_ch1,idx_ch1_ls,LS1Coeffpar_list)->par_rho.Val = Search_LSCoeff_par(1,idx_ch1,idx_ch1_ls,LS1Coeffpar_list_backup)->par_rho.Val;
        Search_LSCoeff_par(1,idx_ch1,idx_ch1_ls,LS1Coeffpar_list)->par_phi.Val = Search_LSCoeff_par(1,idx_ch1,idx_ch1_ls,LS1Coeffpar_list_backup)->par_phi.Val;
    }
    for(int idx_ch1_ls=0;idx_ch1_ls<nLS2_ch1;idx_ch1_ls++){
        Search_LSCoeff_par(2,idx_ch1,idx_ch1_ls,LS2Coeffpar_list)->par_rho.Val = Search_LSCoeff_par(2,idx_ch1,idx_ch1_ls,LS2Coeffpar_list_backup)->par_rho.Val;
        Search_LSCoeff_par(2,idx_ch1,idx_ch1_ls,LS2Coeffpar_list)->par_phi.Val = Search_LSCoeff_par(2,idx_ch1,idx_ch1_ls,LS2Coeffpar_list_backup)->par_phi.Val;
    }

    //Decay chain 2
    int nLS1_ch2 = amp_obj->array_chain[idx_ch2].N1_LS;
    int nLS2_ch2 = amp_obj->array_chain[idx_ch2].N2_LS;
    for(int idx_ch2_ls=0;idx_ch2_ls<nLS1_ch2;idx_ch2_ls++){
        Search_LSCoeff_par(1,idx_ch2,idx_ch2_ls,LS1Coeffpar_list)->par_rho.Val = Search_LSCoeff_par(1,idx_ch2,idx_ch2_ls,LS1Coeffpar_list_backup)->par_rho.Val;
        Search_LSCoeff_par(1,idx_ch2,idx_ch2_ls,LS1Coeffpar_list)->par_phi.Val = Search_LSCoeff_par(1,idx_ch2,idx_ch2_ls,LS1Coeffpar_list_backup)->par_phi.Val;
    }
    for(int idx_ch2_ls=0;idx_ch2_ls<nLS2_ch2;idx_ch2_ls++){
        Search_LSCoeff_par(2,idx_ch2,idx_ch2_ls,LS2Coeffpar_list)->par_rho.Val = Search_LSCoeff_par(2,idx_ch2,idx_ch2_ls,LS2Coeffpar_list_backup)->par_rho.Val;
        Search_LSCoeff_par(2,idx_ch2,idx_ch2_ls,LS2Coeffpar_list)->par_phi.Val = Search_LSCoeff_par(2,idx_ch2,idx_ch2_ls,LS2Coeffpar_list_backup)->par_phi.Val;
    }
    
    Update_Paras();
    CalPDF(array_device_evt_mc,evt_mc,PDF);

    //Recover the paralist
    for(int i=0;i<n_Cpar1;i++){LS1Coeffpar_list[i] = LS1Coeffpar_list_backup[i];}
    for(int i=0;i<n_Cpar2;i++){LS2Coeffpar_list[i] = LS2Coeffpar_list_backup[i];}
    for(int i=0;i<n_Rpar;i++){Respar_list[i] = Respar_list_backup[i];}
    Update_Paras();

    delete[] LS1Coeffpar_list_backup;
    delete[] LS2Coeffpar_list_backup;
    delete[] Respar_list_backup;
}

double NLL_estimator::Cal_log_likelihood(){
    if(fit_type==0){return Cal_log_likelihood_nFit();}
    if(fit_type==1){return Cal_log_likelihood_cFit();}
    return 0.0;
}

double NLL_estimator::Cal_log_likelihood_nFit(){
    //The amplitude, the normalization and the log sums all stay on the GPU.
    CalculateMCNormalization();
    CUDA_CHECK_ERROR(cudaMemset(nll_device, 0, sizeof(double)));

    if(evt_dt>0){
        int blocks = (evt_dt + 255)/256;
        CalPDFDevice(array_device_evt_dt, evt_dt, device_amp2);
        reduce_term_kernel<<<blocks,256>>>(device_amp2, evt_dt, norm_device, nullptr, 0, 0.0, 0.0, reduce_partials);
        finalize_sum_kernel<<<1,256>>>(reduce_partials, blocks, nll_device, 1.0, 1);
    }
    if(evt_bg>0){
        int blocks = (evt_bg + 255)/256;
        CalPDFDevice(array_device_evt_bg, evt_bg, device_amp2);
        reduce_term_kernel<<<blocks,256>>>(device_amp2, evt_bg, norm_device, array_device_evt_bg, 1, 0.0, 0.0, reduce_partials);
        finalize_sum_kernel<<<1,256>>>(reduce_partials, blocks, nll_device, 1.0, 1);
    }

    double lnL = 0.0;
    CUDA_CHECK_ERROR(cudaMemcpy(&lnL, nll_device, sizeof(double), cudaMemcpyDeviceToHost));
    return lnL;
}

double NLL_estimator::Cal_log_likelihood_cFit(){
    if(bg_ratio==-1){ bg_ratio = double(evt_bg)/evt_dt; }

    CalculateMCNormalization();

    int blocks = (evt_dt + 255)/256;
    CalPDFDevice(array_device_evt_dt, evt_dt, device_amp2);
    reduce_term_kernel<<<blocks,256>>>(device_amp2, evt_dt, norm_device, array_device_evt_dt, 2, bg_ratio, Normalization_factor_bg, reduce_partials);
    finalize_sum_kernel<<<1,256>>>(reduce_partials, blocks, nll_device, 1.0, 0);

    double lnL = 0.0;
    CUDA_CHECK_ERROR(cudaMemcpy(&lnL, nll_device, sizeof(double), cudaMemcpyDeviceToHost));
    return lnL;
}

void NLL_estimator::save_root(int file_type, TString file_name_out, TString file_name_in, TString chain_name, TString p4_1_name, TString p4_2_name, TString p4_3_name){

    //Load the input files
    TChain *chain = new TChain(chain_name);
    chain->Add(file_name_in);

    TLorentzVector T4_1,T4_2,T4_3,T4_sec_1,T4_sec_2;
    double p4_1[4],p4_2[4],p4_3[4];
    chain->SetBranchAddress(p4_1_name,&p4_1);
    chain->SetBranchAddress(p4_2_name,&p4_2);
    chain->SetBranchAddress(p4_3_name,&p4_3);
    double p4_sec1[4], p4_sec2[4];
    if(with_sec==true){
        chain->SetBranchAddress(p4_dau1_name_sec,&p4_sec1);
        chain->SetBranchAddress(p4_dau2_name_sec,&p4_sec2);
    }

    //New the output files
    TFile* file = new TFile(file_name_out, "recreate");
    TTree* my_tree;
    if(file_type==0){my_tree = new TTree("Data","Data");}
    if(file_type==1){my_tree = new TTree("BKG","BKG");}
    if(file_type==2){my_tree = new TTree("MC","MC");}

    double *PDF_MC_tot; double norm_factor(0.);
    if(file_type==2){
        PDF_MC_tot = new double[evt_mc];
        CalPDF(array_device_evt_mc,evt_mc,PDF_MC_tot);
        for(int i=0;i<evt_mc;i++){norm_factor = norm_factor + PDF_MC_tot[i];}
        
        double evt_bg_weighted = 0.;
        for(int i=0;i<evt_bg;i++){evt_bg_weighted = evt_bg_weighted + array_evt_bg[i]._bgweight;}
        norm_factor = (evt_dt-evt_bg_weighted)/norm_factor;
    }

    double ***PDF_MC_component;
    if(file_type==2){
        int nchain = amp_obj->nchain;
        //create the PDF matrix
        PDF_MC_component = new double**[nchain];
        for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
            PDF_MC_component[idx_ch1] = new double*[nchain];
            for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
                PDF_MC_component[idx_ch1][idx_ch2] = new double[evt_mc];
                CalPDFComponent(idx_ch1,idx_ch2,PDF_MC_component[idx_ch1][idx_ch2]);
            }
        }

        for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
            for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
                double sum = 0.0;
                for(int i=0;i<evt_mc;i++){
                    sum = sum + PDF_MC_component[idx_ch1][idx_ch2][i];
                }
            }
        }
    }
    

    double m_M23; double m_M13; double m_M12;
    //For decay chain 0->1(23)
    double m_cos_1; double m_cos_23; double m_phi_23;
    //For decay chain 0->2(13)
    double m_cos_2; double m_cos_13; double m_phi_13;
    //For decay chain 0->3(12)
    double m_cos_3; double m_cos_12; double m_phi_12;
    double m_second_cos_c1; double m_second_phi_c1;
    double m_second_cos_c2; double m_second_phi_c2;
    double m_second_cos_c3; double m_second_phi_c3;

    double m_weight_bg;
    double m_weight_tot;
    const int max_nres = 20;
    double m_weight_component[max_nres][max_nres];

    my_tree->Branch("p4_1",p4_1,"p4_1[4]/D");
    my_tree->Branch("p4_2",p4_2,"p4_2[4]/D");
    my_tree->Branch("p4_3",p4_3,"p4_3[4]/D");
    my_tree->Branch("p4_sec1",p4_sec1,"p4_sec1[4]/D");
    my_tree->Branch("p4_sec2",p4_sec2,"p4_sec2[4]/D");
    my_tree->Branch("M23",&m_M23,"m_M23/D");
    my_tree->Branch("M13",&m_M13,"m_M13/D");
    my_tree->Branch("M12",&m_M12,"m_M12/D");
    my_tree->Branch("cos1",&m_cos_1,"m_cos_1/D");
    my_tree->Branch("cos2",&m_cos_2,"m_cos_2/D");
    my_tree->Branch("cos3",&m_cos_3,"m_cos_3/D");
    my_tree->Branch("cos23",&m_cos_23,"m_cos_23/D");
    my_tree->Branch("cos13",&m_cos_13,"m_cos_13/D");
    my_tree->Branch("cos12",&m_cos_12,"m_cos_12/D");
    my_tree->Branch("phi23",&m_phi_23,"m_phi_23/D");
    my_tree->Branch("phi13",&m_phi_13,"m_phi_13/D");
    my_tree->Branch("phi12",&m_phi_12,"m_phi_12/D");
    my_tree->Branch("second_cos_c1",&m_second_cos_c1,"m_second_cos_c1/D");
    my_tree->Branch("second_phi_c1",&m_second_phi_c1,"m_second_phi_c1/D");
    my_tree->Branch("second_cos_c2",&m_second_cos_c2,"m_second_cos_c2/D");
    my_tree->Branch("second_phi_c2",&m_second_phi_c2,"m_second_phi_c2/D");
    my_tree->Branch("second_cos_c3",&m_second_cos_c3,"m_second_cos_c3/D");
    my_tree->Branch("second_phi_c3",&m_second_phi_c3,"m_second_phi_c3/D");
    if(file_type==1){
        my_tree->Branch("weight_bg",&m_weight_bg,"m_weight_bg/D");
    }
    if(file_type==2){
        my_tree->Branch("weight_tot",&m_weight_tot,"m_weight_tot/D");
        my_tree->Branch("weight_component", m_weight_component, Form("m_weight_component[%d][%d]/D",max_nres,max_nres));
    }

    int Ntot(0); Event* arr_evt;
    if(file_type==0){Ntot = evt_dt;arr_evt = array_evt_dt;}
    if(file_type==1){Ntot = evt_bg;arr_evt = array_evt_bg;}
    if(file_type==2){Ntot = evt_mc;arr_evt = array_evt_mc;}

    for (Int_t evt_loop=0; evt_loop<Ntot; evt_loop++)
    {   
        chain->GetEntry(evt_loop);
        T4_1.SetPxPyPzE(p4_1[0],p4_1[1],p4_1[2],p4_1[3]);
        T4_2.SetPxPyPzE(p4_2[0],p4_2[1],p4_2[2],p4_2[3]);
        T4_3.SetPxPyPzE(p4_3[0],p4_3[1],p4_3[2],p4_3[3]);

        TVector3 boostVector = -(T4_1+T4_2+T4_3).BoostVector();
        T4_1.Boost(boostVector);
        T4_2.Boost(boostVector);
        T4_3.Boost(boostVector);

        m_M23 = (T4_2+T4_3).M(); m_cos_1 = T4_1.CosTheta();
        m_M13 = (T4_1+T4_3).M(); m_cos_2 = T4_2.CosTheta();
        m_M12 = (T4_1+T4_2).M(); m_cos_3 = T4_3.CosTheta();

        TVector3 Lab_zaxis(0.0,0.0,1.0);
        TVector3 decay_plane_1 = Lab_zaxis.Cross(T4_1.Vect());
        TVector3 decay_plane_2 = (T4_2.Vect()).Cross((T4_3.Vect()));
        m_phi_23 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_2.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);

        decay_plane_1 = Lab_zaxis.Cross(T4_2.Vect());
        decay_plane_2 = (T4_1.Vect()).Cross((T4_3.Vect()));
        m_phi_13 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_1.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);

        decay_plane_1 = Lab_zaxis.Cross(T4_3.Vect());
        decay_plane_2 = (T4_1.Vect()).Cross((T4_2.Vect()));
        m_phi_12 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_1.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);

        boostVector = -(T4_2+T4_3).BoostVector();
        T4_1.Boost(boostVector);
        T4_2.Boost(boostVector);
        T4_3.Boost(boostVector);
        m_cos_23 = cos((-T4_1.Vect()).Angle(T4_2.Vect()));

        boostVector = -(T4_1+T4_3).BoostVector();
        T4_1.Boost(boostVector);
        T4_2.Boost(boostVector);
        T4_3.Boost(boostVector);
        m_cos_13 = cos((-T4_2.Vect()).Angle(T4_1.Vect()));

        boostVector = -(T4_1+T4_2).BoostVector();
        T4_1.Boost(boostVector);
        T4_2.Boost(boostVector);
        T4_3.Boost(boostVector);
        m_cos_12 = cos((-T4_3.Vect()).Angle(T4_1.Vect()));

        //calculate the angle of secondary decays in different chains
        if(with_sec){
            double cos_sec[3][3]={0.};double phi_sec[3][3] = {0.};

            for(int idx_chain=0;idx_chain<3;idx_chain++){
                //0->1+(23),(23)->2+3
                if(idx_chain==0){
                    T4_1.SetPxPyPzE(p4_1[0],p4_1[1],p4_1[2],p4_1[3]);
                    T4_2.SetPxPyPzE(p4_2[0],p4_2[1],p4_2[2],p4_2[3]);
                    T4_3.SetPxPyPzE(p4_3[0],p4_3[1],p4_3[2],p4_3[3]);
                }
                if(idx_chain==1){
                    T4_2.SetPxPyPzE(p4_1[0],p4_1[1],p4_1[2],p4_1[3]);
                    T4_1.SetPxPyPzE(p4_2[0],p4_2[1],p4_2[2],p4_2[3]);
                    T4_3.SetPxPyPzE(p4_3[0],p4_3[1],p4_3[2],p4_3[3]);
                }
                if(idx_chain==2){
                    T4_3.SetPxPyPzE(p4_1[0],p4_1[1],p4_1[2],p4_1[3]);
                    T4_2.SetPxPyPzE(p4_2[0],p4_2[1],p4_2[2],p4_2[3]);
                    T4_1.SetPxPyPzE(p4_3[0],p4_3[1],p4_3[2],p4_3[3]);
                }

                T4_sec_1.SetPxPyPzE(p4_sec1[0],p4_sec1[1],p4_sec1[2],p4_sec1[3]);
                T4_sec_2.SetPxPyPzE(p4_sec2[0],p4_sec2[1],p4_sec2[2],p4_sec2[3]);

                boostVector = -(T4_1+T4_2+T4_3).BoostVector();
                T4_1.Boost(boostVector);T4_2.Boost(boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                //dau1 -> sec1 + sec2
                decay_plane_1 = Lab_zaxis.Cross(T4_1.Vect());
                decay_plane_2 = (T4_sec_1.Vect()).Cross((T4_sec_2.Vect()));
                double sec_phi1 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_1.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);
                boostVector = -(T4_sec_1+T4_sec_2).BoostVector();
                T4_1.Boost(boostVector);T4_2.Boost(boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                double sec_cos1 = cos((-(T4_2+T4_3).Vect()).Angle(T4_sec_1.Vect()));
                T4_1.Boost(-boostVector);T4_2.Boost(-boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                //dau2 -> sec1 + sec2
                boostVector = -(T4_2+T4_3).BoostVector();
                T4_1.Boost(boostVector);T4_2.Boost(boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                decay_plane_1 = (T4_2.Vect()).Cross(T4_1.Vect());
                decay_plane_2 = (T4_sec_1.Vect()).Cross((T4_sec_2.Vect()));
                double sec_phi2 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_1.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);
                boostVector = -(T4_sec_1+T4_sec_2).BoostVector();
                T4_1.Boost(boostVector);T4_2.Boost(boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                double sec_cos2 = cos((-T4_3.Vect()).Angle(T4_sec_1.Vect()));
                //dau3 -> sec1 + sec2
                T4_1.Boost(-boostVector);T4_2.Boost(-boostVector);T4_3.Boost(-boostVector);T4_sec_1.Boost(-boostVector);T4_sec_2.Boost(-boostVector);
                decay_plane_1 = (T4_3.Vect()).Cross(T4_1.Vect());
                decay_plane_2 = (T4_sec_1.Vect()).Cross((T4_sec_2.Vect()));
                double sec_phi3 = ((decay_plane_1.Cross(decay_plane_2)).Dot(T4_1.Vect())>0? 1.0 : -1.0) * decay_plane_1.Angle(decay_plane_2);
                boostVector = -(T4_sec_1+T4_sec_2).BoostVector();
                T4_1.Boost(boostVector);T4_2.Boost(boostVector);T4_3.Boost(boostVector);T4_sec_1.Boost(boostVector);T4_sec_2.Boost(boostVector);
                double sec_cos3 = cos((-T4_2.Vect()).Angle(T4_sec_1.Vect()));

                cos_sec[idx_chain][0] = sec_cos1;
                cos_sec[idx_chain][1] = sec_cos2;
                cos_sec[idx_chain][2] = sec_cos3;
                phi_sec[idx_chain][0] = sec_phi1;
                phi_sec[idx_chain][1] = sec_phi2;
                phi_sec[idx_chain][2] = sec_phi3;
            }

            int idx_sec = amp_obj->idx_sec;
            if(idx_sec==1){
                m_second_cos_c1=cos_sec[0][0]; m_second_phi_c1=phi_sec[0][0];
                m_second_cos_c2=cos_sec[1][1]; m_second_phi_c2=phi_sec[1][1];
                m_second_cos_c3=cos_sec[2][2]; m_second_phi_c3=phi_sec[2][2];
            }
            if(idx_sec==2){
                m_second_cos_c1=cos_sec[0][1]; m_second_phi_c1=phi_sec[0][1];
                m_second_cos_c2=cos_sec[1][0]; m_second_phi_c2=phi_sec[1][0];
                m_second_cos_c3=cos_sec[2][1]; m_second_phi_c3=phi_sec[2][1];
            }
            if(idx_sec==3){
                m_second_cos_c1=cos_sec[0][2]; m_second_phi_c1=phi_sec[0][2];
                m_second_cos_c2=cos_sec[1][2]; m_second_phi_c2=phi_sec[1][2];
                m_second_cos_c3=cos_sec[2][0]; m_second_phi_c3=phi_sec[2][0];
            }
        }
        if(file_type==1){m_weight_bg = arr_evt[evt_loop]._bgweight;}
        
        if(file_type==2){
            m_weight_tot = PDF_MC_tot[evt_loop]*norm_factor;
            int nchain = amp_obj->nchain;
            for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
                for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
                    m_weight_component[idx_ch1][idx_ch2] = PDF_MC_component[idx_ch1][idx_ch2][evt_loop]*norm_factor;
                }
            }
        }
        my_tree->Fill();
    }

    if(file_type==2){
        delete PDF_MC_tot;
        int nchain = amp_obj->nchain;
        for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
            for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
                delete PDF_MC_component[idx_ch1][idx_ch2];
            }
            delete PDF_MC_component[idx_ch1];
        }
    }

    file->Write();
    file->Close();
}

void NLL_estimator::GetFitFraction(double** Fit_Fraction){
    
    double *PDF_MC_tot;
    PDF_MC_tot = new double[evt_mc];
    CalPDF(array_device_evt_mc,evt_mc,PDF_MC_tot);
    double sum_weight_tot = 0.0;
    for(int i=0;i<evt_mc;i++){sum_weight_tot=sum_weight_tot+PDF_MC_tot[i];}


    double ***PDF_MC_component;
    int nchain = amp_obj->nchain;
    //create the PDF matrix
    PDF_MC_component = new double**[nchain];
    for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
        PDF_MC_component[idx_ch1] = new double*[nchain];
        for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
            PDF_MC_component[idx_ch1][idx_ch2] = new double[evt_mc];
            CalPDFComponent(idx_ch1,idx_ch2,PDF_MC_component[idx_ch1][idx_ch2]);
        }
    }

    for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
        for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
            Fit_Fraction[idx_ch1][idx_ch2] = 0.0;
            for(int i=0;i<evt_mc;i++){
                Fit_Fraction[idx_ch1][idx_ch2] = Fit_Fraction[idx_ch1][idx_ch2] + PDF_MC_component[idx_ch1][idx_ch2][i];
            }
            Fit_Fraction[idx_ch1][idx_ch2] = Fit_Fraction[idx_ch1][idx_ch2]/sum_weight_tot;
        }
    }

    for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
        for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
            if(idx_ch1==idx_ch2) continue;
            Fit_Fraction[idx_ch1][idx_ch2] = Fit_Fraction[idx_ch1][idx_ch2] - Fit_Fraction[idx_ch1][idx_ch1] - Fit_Fraction[idx_ch2][idx_ch2];
        }
    }

    delete PDF_MC_tot;
    for(int idx_ch1=0;idx_ch1<nchain;idx_ch1++){
        for(int idx_ch2=0;idx_ch2<nchain;idx_ch2++){
            delete PDF_MC_component[idx_ch1][idx_ch2];
        }
        delete PDF_MC_component[idx_ch1];
    }
    
}
