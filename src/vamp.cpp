#include <vector>
#include <algorithm>
#include <iostream>
#include <mpi.h>
#include <cmath>
#include <numeric>
#include <random>
#include <omp.h>
#include <fstream>
#include <cfloat>
#include "na_lut.hpp"
#include "dotp_lut.hpp"
#include "vamp.hpp"
#include "data.hpp"
#include "utilities.hpp"
#include <boost/math/distributions/students_t.hpp>
#include <stdexcept>

//******************
//  CONSTRUCTORS 
//******************

// -> DESCRIPTION: constructor in which all parameters are manually specified
vamp::vamp(int N, int M,  int Mt, double gam1, double gamw, int max_iter, double rho, std::vector<double> vars, std::vector<double> probs, std::vector<double> true_signal, int rank, std::string out_dir, std::string out_name, std::string model, Options opt) :
    N(N), M(M), Mt(Mt), C(opt.get_C()), gam1(gam1), gamw(gamw), gam2(0), eta1(0), eta2(0),
    init_est(opt.get_init_est()), max_iter(max_iter), rho(rho), vars(vars), seed(opt.get_seed()),
    probs(probs), out_dir(out_dir), out_name(out_name), true_signal(true_signal),
    estimate_file(opt.get_estimate_file()), learn_vars(opt.get_learn_vars()), model(model),
    gamma_damp(opt.get_gamma_damp()), gamw_damp(opt.get_gamw_damp()), sublinear_var(opt.get_sublinear_var()), h2_proj(opt.get_h2_proj()), tl_mask_missing(opt.get_tl_mask_missing()), use_maf_tl(opt.get_use_maf_tl()), gamma_hyper(opt.get_gamma_hyper()), use_freeze(opt.get_use_freeze()),
    freeze_index_file(opt.get_freeze_index_file()), redglob(opt.get_redglob()), rank(rank),
    r1_add_info_file(opt.get_r1_add_info_file()), scheduler(opt.get_scheduler()),
    gam1_add_info(opt.get_gam1_add_info()), a_scale_start_iter(opt.get_a_scale_start_iter()),
    a_scale(opt.get_a_scale()) 
{
    x1_hat = std::vector<double> (M, 0.0);
    x2_hat = std::vector<double> (M, 0.0);
    r1 = std::vector<double> (M, 0.0);
    r2 = std::vector<double> (M, 0.0);
    p1 = std::vector<double> (N, 0.0);
    
    EM_max_iter = opt.get_EM_max_iter();
    EM_err_thr = opt.get_EM_err_thr();
    CG_max_iter = opt.get_CG_max_iter();
    use_lmmse_damp = opt.get_use_lmmse_damp();
    stop_criteria_thr = opt.get_stop_criteria_thr();
    probit_var = opt.get_probit_var();

    gam1_init = opt.get_gam1_init();
    gamw_init = opt.get_gamw_init();
    r1_init_file = opt.get_estimate_file();  

    initialize_prior(this->probs, this->vars, N, Mt, rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);

    use_tl_lmmse = opt.get_use_tl_lmmse();
    gamma_tls    = opt.get_gamma_tls();
    r_tl_files   = opt.get_r_tl_files();

    r_tls.clear();

    maf_pop1_file  = opt.get_maf_pop1_file();
    maf_pop2_files = opt.get_maf_pop2_files();

    maf_pop1_target.clear();
    maf_pop2_sources.clear();
}

// -> DESCRIPTION: constructor in which all parameters are passed from an Options class
vamp::vamp(int M, double gam1, double gamw, std::vector<double> true_signal, int rank, Options opt):
    M(M), C(opt.get_C()), gam1(gam1), gamw(gamw), gam2(0), eta1(0), eta2(0),
    rho(opt.get_rho()), probs(opt.get_probs()), out_dir(opt.get_out_dir()),
    out_name(opt.get_out_name()), learn_vars(opt.get_learn_vars()), seed(opt.get_seed()),
    true_signal(true_signal), model(opt.get_model()), redglob(opt.get_redglob()),
    init_est(opt.get_init_est()), use_freeze(opt.get_use_freeze()),
    freeze_index_file(opt.get_freeze_index_file()), estimate_file(opt.get_estimate_file()),
    store_pvals(opt.get_store_pvals()), gamma_damp(opt.get_gamma_damp()), gamw_damp(opt.get_gamw_damp()), sublinear_var(opt.get_sublinear_var()), h2_proj(opt.get_h2_proj()), tl_mask_missing(opt.get_tl_mask_missing()), use_maf_tl(opt.get_use_maf_tl()), gamma_hyper(opt.get_gamma_hyper()), rank(rank),
    use_lmmse_damp(opt.get_use_lmmse_damp()),
    scheduler(opt.get_scheduler()), r1_add_info_file(opt.get_r1_add_info_file()),
    gam1_add_info(opt.get_gam1_add_info()), a_scale_start_iter(opt.get_a_scale_start_iter()),
    a_scale(opt.get_a_scale())  
{
    N = opt.get_N();
    Mt = opt.get_Mt();
    max_iter = opt.get_iterations();
    
    x1_hat = std::vector<double> (M, 0.0);
    x2_hat = std::vector<double> (M, 0.0);
    p1 = std::vector<double> (N, 0.0);
    r1 = std::vector<double> (M, 0.0);
    r2 = std::vector<double> (M, 0.0);
    
    EM_max_iter = opt.get_EM_max_iter();
    EM_err_thr = opt.get_EM_err_thr();
    CG_max_iter = opt.get_CG_max_iter();
    stop_criteria_thr = opt.get_stop_criteria_thr();
    vars = opt.get_vars();
    probit_var = opt.get_probit_var();

    gam1_init = opt.get_gam1_init();
    gamw_init = opt.get_gamw_init();
    r1_init_file = opt.get_estimate_file(); 

    initialize_prior(this->probs, this->vars, N, Mt, rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);   

    use_tl_lmmse = opt.get_use_tl_lmmse();
    gamma_tls    = opt.get_gamma_tls();
    r_tl_files   = opt.get_r_tl_files();

    r_tls.clear();

    maf_pop1_file  = opt.get_maf_pop1_file();
    maf_pop2_files = opt.get_maf_pop2_files();

    maf_pop1_target.clear();
    maf_pop2_sources.clear();
}

//*********************************
// VAMP - MAIN INFERENCE PROCEDURE
//*********************************
std::vector<double> vamp::infere( data* dataset ){

    if (use_tl_lmmse && r_tls.empty()) {
        const int S = dataset->get_S();
        const std::size_t nsrc = r_tl_files.size();

        r_tls.resize(nsrc);

        for (std::size_t s = 0; s < nsrc; ++s) {
            r_tls[s] = mpi_read_vec_from_file(r_tl_files[s], M, S);

            // Scale beta_TL to match internal VAMP scaling
            for (double& v : r_tls[s])
                v *= std::sqrt((double)N);

            // Scale gamma_TL to match internal VAMP scaling
            gamma_tls[s] /= (double)N;

            if (rank == 0) {
                std::cout << "[TL-LMMSE] Loaded source " << s
                        << ": r_tl_file = " << r_tl_files[s]
                        << ", gamma_tl = " << gamma_tls[s] << "\n";
            }
        }
    }

    if (use_tl_lmmse &&
        !maf_pop1_file.empty() &&
        !maf_pop2_files.empty() &&
        maf_pop1_target.empty()) {

        const int S = dataset->get_S();
        const std::size_t nsrc = maf_pop2_files.size();

        // Load target MAF once
        maf_pop1_target = read_maf_from_frq(maf_pop1_file, M, S, &avail_pop1_target);

        // Load one source MAF per TL source
        maf_pop2_sources.resize(nsrc);
        avail_pop2_sources.resize(nsrc);

        for (std::size_t s = 0; s < nsrc; ++s) {
            maf_pop2_sources[s] = read_maf_from_frq(maf_pop2_files[s], M, S, &avail_pop2_sources[s]);

            if (rank == 0) {
                long navail = 0;
                for (double v : avail_pop2_sources[s]) if (v > 0.0) navail++;
                std::cout << "[TL-LMMSE] source " << s << " has data for "
                          << navail << " / " << M << " SNPs on this rank\n";
            }

            if (rank == 0) {
                std::cout << "[TL-LMMSE] Loaded source MAF " << s
                        << ": target = " << maf_pop1_file
                        << ", source = " << maf_pop2_files[s] << "\n";
            }
        }

        if (rank == 0)
            std::cout << "[TL-LMMSE] Target and source MAF files loaded.\n";
    }

    y = (*dataset).get_phen();

    // we scale mixture variances of effects by N (since the design matrix is scaled by 1/sqrt(N))
    for (int i=0; i<vars.size(); i++)
        vars[i] *= N;

    // forming cross-validation subset, if needed
    if (use_cross_val == 1){
        SB_cross = (int) (0.98 * (*dataset).get_mbytes());
        if (rank == 0){
            std::cout << "N_cross = " << N - 4*SB_cross << std::endl;
            std::cout << "N - N_cross = " << 4*SB_cross << std::endl;
        }
        for (int i=0; i<vars.size(); i++)
            vars[i] *= (double) (4*SB_cross) / (double) N;
    }
    
    if (model == "linear")
        return infere_linear(dataset);
    else
        throw std::runtime_error("invalid model specification: only 'linear' is enabled"); 

    return std::vector<double> (M, 0.0);
}

//**************
// VAMP LINEAR 
//**************
std::vector<double> vamp::infere_linear(data* dataset){

    int Nold;
    double prev_R2_cross = -1;
    double rho_cross;
    if (use_cross_val == 1){
        SBglob = 0;
        LBglob = SB_cross;
        redglob = 1;
        Nold = N;
        N = 4*SB_cross;
    }

    // parsing scheduler
    double sch_begin, sch_step_size, sch_first, sch_second;
    int sch_begin_it, sch_num_steps;
    std::string scheduler_mode;
    if (scheduler != "")
    {
        std::vector<std::string> scheduler_parts;
        std::stringstream ss(scheduler);
        std::string item;

        while (std::getline(ss, item, ':')) {
            if (!item.empty() && item.back() == ':') item.pop_back(); 
            scheduler_parts.push_back(item);
        }

        if (scheduler_parts.size() < 2) {
            std::cerr << "Invalid input format.\n";
        }

        scheduler_mode  = scheduler_parts[0];

        if (scheduler_mode == "linear" && scheduler_parts.size() == 4) {
            sch_begin = std::stod(scheduler_parts[1]);
            sch_num_steps = std::stoi(scheduler_parts[2]);
            sch_step_size = std::stod(scheduler_parts[3]);
            if(rank == 0) std::cout << "Mode: Linear\nBegin: " << sch_begin << "\nNum Steps: " << sch_num_steps << "\nStep Size: " << sch_step_size << "\n";
        }
        else if (scheduler_mode == "two-step" && scheduler_parts.size() == 4) {
            sch_first = std::stod(scheduler_parts[1]);
            sch_second = std::stod(scheduler_parts[2]);
            sch_begin_it = std::stod(scheduler_parts[3]);
            if(rank == 0) std::cout << "Mode: Two-step\nFirst Scale: " << sch_first << "\nSecond Scale: " << sch_second << "\nBegin it: " << sch_begin_it << "\n";
        }
        else {
            std::cerr << "Invalid input format or parameters.\n";
        }
    }

    std::vector<double> freeze_ind;
    if (use_freeze == 1)
        freeze_ind = read_vec_from_file(freeze_index_file, M, (*dataset).get_S());

    std::vector<double> x1_hat_d(M, 0.0);
    std::vector<double> x1_hat_d_prev(M, 0.0);
    std::vector<double> x1_hat_stored(M, 0.0);
    std::vector<double> x1_hat_prev(M, 0.0);
    alpha1 = 0;

    std::vector<double> y =  (*dataset).filter_pheno();
    r1 = std::vector<double> (M, 0.0);

    if (gam1_init != -1){
        gam1 = gam1_init;
        gamw = gamw_init;
        std::vector<double> r1_init = mpi_read_vec_from_file(r1_init_file, M, (*dataset).get_S()); 
        for (int i=0; i<M; i++)
            r1_init[i] /= sqrt(N);
        r1 = r1_init; 
    }

    if (init_est == 1){
        std::vector<double> x_est;
        int pos_dot = estimate_file.find(".");
        std::string end_est_file_name = estimate_file.substr(pos_dot + 1);
        if (end_est_file_name == "bin")
            x_est = mpi_read_vec_from_file(estimate_file, M, (*dataset).get_S());
        else
            x_est = read_vec_from_file(estimate_file, M, (*dataset).get_S());

        for (int i0 = 0; i0 < x_est.size(); i0++)
            x_est[i0] *= sqrt( (double) N );

        x1_hat = x_est;
        r1 = x_est;
    }

    if (r1_add_info_file != ""){
        int pos_dot = r1_add_info_file.find(".");
        std::string end_r1_add_file_name = r1_add_info_file.substr(pos_dot + 1);
        if (end_r1_add_file_name == "bin")
            r1_add_info = mpi_read_vec_from_file(r1_add_info_file, M, (*dataset).get_S());
        else
            r1_add_info = read_vec_from_file(r1_add_info_file, M, (*dataset).get_S());
            
        for (int i = 0; i < M; i++)
            r1_add_info[i] *= sqrt( (double) N );
        gam1_add_info /= (double) N;

        if (rank == 0){
            std::cout << "gam1_add_info = " << gam1_add_info << "\n";
            std::cout << "r1_add_info[0] = " << r1_add_info[0] << "\n";
            std::cout << "a_scale = " << a_scale << "\n";
        }
    }

    for (int it = 1; it <= max_iter; it++)
    {    
        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        // %%%%%%%%%%% Denoising step %%%%%%%%%%%%%%
        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        double start_denoising = MPI_Wtime();

        if (rank == 0)
            std::cout << "\n********************\niteration = "<< it << "\n********************\n->DENOISING\n";

        x1_hat_prev = x1_hat;
        probs_before = probs;
        vars_before = vars;
        double alpha1_prev = alpha1;

        double gam1_reEst_prev;
        int it_revar = 1;

        for (; it_revar <= auto_var_max_iter; it_revar++){
            for (int i = 0; i < M; i++){
                if (!use_tl_lmmse && r1_add_info_file != "" && a_scale_start_iter <= it)
                    x1_hat[i] = g1_transfer(r1[i], gam1, r1_add_info[i], gam1_add_info, a_scale);
                else
                    x1_hat[i] = g1(r1[i], gam1);
            }

            if (it==1 && init_est==1)
                x1_hat = r1;

            std::vector<double> x1_hat_m_r1 = x1_hat;
            for (int i0 = 0; i0 < x1_hat_m_r1.size(); i0++)
                x1_hat_m_r1[i0] = x1_hat_m_r1[i0] - r1[i0];

            double sum_d = 0;
            for (int i=0; i<M; i++)
            {
                if (!use_tl_lmmse && r1_add_info_file != "")
                    x1_hat_d[i] = g1d_transfer(r1[i], gam1, r1_add_info[i], gam1_add_info, a_scale);
                else 
                    x1_hat_d[i] = g1d(r1[i], gam1);
                    
                if (!use_freeze || (use_freeze && freeze_ind[i]==0))
                    sum_d += x1_hat_d[i];
            }

            alpha1 = 0;
            MPI_Allreduce(&sum_d, &alpha1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            alpha1 /= Mt;
            eta1 = gam1 / alpha1;

            if (rank == 0)
                std::cout << "alpha1 = " << alpha1 << std::endl;

            if (it <= 1) break;

            gam1_reEst_prev = gam1;
            if (it > 1){
                double gam1_candidate = std::min( std::max(  1.0 / (1.0/eta1 + l2_norm2(x1_hat_m_r1, 1)/Mt), gamma_min ), gamma_max );
                gam1 = gamma_damp * gam1_candidate + (1.0 - gamma_damp) * gam1_reEst_prev;
            }
            else
                break;

            updatePrior(0);

            if (rank == 0 && it_revar % 1 == 0)
                std::cout << "[old] it_revar = " << it_revar << ": gam1 = " << gam1 << std::endl;

            if ( abs(gam1 - gam1_reEst_prev) < 1e-3 )
                break;
        }

        gam1s.push_back(gam1);

        if (rank == 0)
            std::cout << "A total of " << std::max(it_revar - 1,1) << " variance and prior tuning iterations were performed\n";
        
        if (it > 1){ 
            std::vector<double> x1_hat_temp = x1_hat;
            for (int i = 0; i < M; i++)
                if (!use_freeze || (use_freeze && freeze_ind[i] == 0))
                    x1_hat[i] = rho * x1_hat[i] + (1-rho) * x1_hat_prev[i];

            if (use_cross_val == 1){
                int cross_it = 1;
                double currR2;
                rho_cross = rho;
                
                while(cross_it <= 25){
                    std::vector<double> z_cross =  (*dataset).Ax(x1_hat.data(), SB_cross, (*dataset).get_mbytes() - SB_cross);
                    for (int j=0; j<z_cross.size(); j++)
                        z_cross[j] *= sqrt( (double) ( 4 * ((*dataset).get_mbytes() - SB_cross) ) / (double) (4*SB_cross) );

                    double l2_pred_err2 = 0;
                    for (int i0 = SB_cross; i0 < (*dataset).get_mbytes(); i0++)
                        for (int k=0; k<4; k++)
                            if (4*i0 + k < Nold)
                                l2_pred_err2 += (y[4*i0 + k] - z_cross[4*(i0-SB_cross) + k]) * (y[4*i0 + k] - z_cross[4*(i0-SB_cross) + k]);

                    std::vector<double> y_cross (Nold - 4*SB_cross, 0.0); 
                    for (int i=0; i<y_cross.size(); i++)
                        y_cross[i] = y[4*SB_cross + i];

                    double stdev = calc_stdev(y_cross);
                    currR2 = 1 - l2_pred_err2 / ( stdev * stdev * y_cross.size() );
                    
                    if (rank == 0) std::cout << "[cross_val, it = " << cross_it << "] R2 = " << currR2 << std::endl;
                    
                    if (it == 1){
                        prev_R2_cross = currR2;
                        break;
                    }

                    if (currR2 < 1 * prev_R2_cross){
                        rho_cross *= 0.90;
                        if (rank == 0) std::cout << "[cross_val] rho_cross = " << rho_cross << std::endl;
                        for (int i = 0; i < M; i++)
                            x1_hat[i] = rho_cross * x1_hat_temp[i] + (1-rho_cross) * x1_hat_prev[i];
                    }
                    else{
                        prev_R2_cross = currR2;
                        break;
                    }   
                    cross_it++;
                }
            }
            
            if (use_cross_val == 1 && it > 1)
                alpha1 = rho_cross * alpha1 + (1-rho_cross) * alpha1_prev;
            else if (it > 1)
                alpha1 = rho * alpha1 + (1-rho) * alpha1_prev;
        }

        double start_z1= MPI_Wtime();
        if (use_cross_val == 1)
            z1 = (*dataset).Ax(x1_hat.data(), SBglob, LBglob);
        else
            z1 = (*dataset).Ax(x1_hat.data());
        double end_z1= MPI_Wtime();

        MPI_Barrier(MPI_COMM_WORLD);

        if (rank == 0) {
            std::cout << "time needed to calculate z1 = " << end_z1 - start_z1 << " seconds\n";
            std::cout << "rho = " << rho << "\n";
        }

        double scale = sqrt(N);
        double start_saving = MPI_Wtime();
        int S = (*dataset).get_S();
        
        std::string filepath_out = out_dir + out_name + "_it_" + std::to_string(it) + ".bin";
        for (int i0=0; i0<x1_hat_stored.size(); i0++)
            x1_hat_stored[i0] =  x1_hat[i0] / scale;
        mpi_store_vec_to_file(filepath_out, x1_hat_stored, S, M);

        std::string filepath_out_r1 = out_dir + out_name + "_r1_it_" + std::to_string(it) + ".bin";
        std::vector<double> r1_stored = r1;
        for (int i0=0; i0<r1_stored.size(); i0++)
            r1_stored[i0] =  r1[i0] / scale;
        mpi_store_vec_to_file(filepath_out_r1, r1_stored, S, M);

        double end_saving = MPI_Wtime();
        if (rank == 0) std::cout << "time needed to save beta1 = " << end_saving - start_saving << " seconds\n";

        gam_before = gam2;
        gam2 = std::min(std::max(eta1 - gam1, gamma_min), gamma_max);

        if (rank == 0){
            std::cout << "eta1 = " << eta1 << "\n";
            std::cout << "gam2 = " << gam2 << "\n";
        }

        if (use_lmmse_damp == 1) r2_prev = r2;
        r2_prev = r2;

        for (int i = 0; i < M; i++)
            r2[i] = (eta1 * x1_hat[i] - gam1 * r1[i]) / gam2;

        if (use_lmmse_damp == 1){
            double xi = std::min(2*rho, 1.0);
            if (it > 1)
                gam2 = 1.0 / pow( xi / sqrt(gam2) + (1-xi) / sqrt(gam_before), 2);
        }

        double xi = std::min(2 * std::min(alpha1, alpha2), 1.0);
        rho = std::max(rho, xi);

        double se_dev = 0;
        for (int i0=0; i0<M; i0++)
            se_dev += (r2[i0] - scale*true_signal[i0])*(r2[i0] - scale*true_signal[i0]);
            
        double se_dev_total = 0;
        MPI_Allreduce(&se_dev, &se_dev_total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        if (rank == 0) std::cout << "true gam2 = " << Mt / se_dev_total << std::endl;
        
        double start_prior_up = MPI_Wtime();
        if (auto_var_max_iter == 0 || it <=1)
            updatePrior(1);
        double end_prior_up = MPI_Wtime();
        
        if (rank == 0) std::cout << "time needed to calculate conditional expectation = " << end_prior_up - start_prior_up << " seconds\n";
    
        err_measures(dataset, 1);

        double end_denoising = MPI_Wtime();
        if (rank == 0) std::cout << "denoising step took " << end_denoising - start_denoising << " seconds.\n";

        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        // %%%%%%%%%% LMMSE step %%%%%%%%%%%%%%
        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        std::string filepath_out_r2 = out_dir + out_name + "_r2_it_" + std::to_string(it) + ".bin";
        std::vector<double> r2_stored = r2;
        for (int i0=0; i0<r2_stored.size(); i0++)
            r2_stored[i0] =  r2[i0] / scale;
        mpi_store_vec_to_file(filepath_out_r2, r2_stored, S, M);

        double start_lmmse_step = MPI_Wtime();
        if (rank == 0) std::cout << "______________________\n->LMMSE\n";

        double start_CG = MPI_Wtime();    

       /* ============================================================
        LMMSE via CG – Multi-source TL, scalar gamma per source
        ============================================================ */
        if (use_tl_lmmse) {
            gamma_tl_vec.assign(M, 0.0);
            tl_rhs_vec.assign(M, 0.0);

            const std::size_t nsrc = r_tls.size();

            for (int i = 0; i < M; ++i) {
                double gamma_sum_i = 0.0;
                double rhs_sum_i = 0.0;

                for (std::size_t s = 0; s < nsrc; ++s) {
                    // The joint panel is the union over ancestries, so a source may carry
                    // no genotype data at this SNP. Its r1 there is ~0 only because the
                    // denoiser saw a constant column, not because the effect is estimated
                    // to be zero -- feeding that in at full precision actively drags the
                    // target's estimate toward zero. Contribute neither precision nor a
                    // value for such SNPs; if no source has data the SNP simply falls back
                    // to target-only inference (gamma_tl_vec[i] == 0).
                    if (tl_mask_missing == 1 &&
                        s < avail_pop2_sources.size() &&
                        !avail_pop2_sources[s].empty() &&
                        avail_pop2_sources[s][i] == 0.0) {
                        continue;
                    }

                    double w_si = 1.0;

                    if (use_maf_tl &&
                        !maf_pop1_target.empty() &&
                        !maf_pop2_sources.empty()) {

                        const double maf_diff = maf_pop1_target[i] - maf_pop2_sources[s][i];
                        w_si = std::exp(-gamma_hyper * maf_diff * maf_diff);
                    }

                    // One scalar gamma per source population
                    const double gamma_si = gamma_tls[s] * w_si;

                    gamma_sum_i += gamma_si;
                    rhs_sum_i   += gamma_si * r_tls[s][i];
                }

                gamma_tl_vec[i] = gamma_sum_i;
                tl_rhs_vec[i]   = rhs_sum_i;
            }
        }

        std::vector<double> b;
        if (use_cross_val == 1)
            b = dataset->ATx(y.data(), SBglob, LBglob);
        else
            b = dataset->ATx(y.data());

        for (int i = 0; i < M; ++i)
        {
            b[i] = gamw * b[i] + gam2 * r2[i];

            if (use_tl_lmmse)
                b[i] += tl_rhs_vec[i];
        }

        x2_hat = precondCG_solver(
                    b,
                    (it == 1 ? std::vector<double>(M,0.0) : mu_CG_last),
                    gamw, 1, dataset, redglob );

        std::string filepath_out_x2 = out_dir + out_name + "_it_" + std::to_string(it) + "_x2_hat.bin";
        std::vector<double> x2_hat_stored = x2_hat;
        for (int i0=0; i0<x2_hat_stored.size(); i0++)
            x2_hat_stored[i0] =  x2_hat[i0] / scale;
        mpi_store_vec_to_file(filepath_out_x2, x2_hat_stored, S, M);
        
        double end_CG = MPI_Wtime();
        if (rank == 0) std::cout << "CG took "  << end_CG - start_CG << " seconds.\n";

        double start_onsager = MPI_Wtime();
        alpha2 = g2d_onsager(gam2, gamw, dataset); 
        double end_onsager = MPI_Wtime();

        if (rank == 0) {
            std::cout << "onsager took "  << end_onsager - start_onsager << " seconds.\n";
            std::cout << "alpha2 = " << alpha2 << std::endl;
        }

        eta2 = gam2 / alpha2;

        if (rank == 0)
            std::cout << "eta2 = " << eta2 << std::endl;

        // =========================================================================
        // ---- ADAPTIVE TRANSFER PRECISION (gamma_base & gamma_hyper) EM-UPDATE
        // =========================================================================
        // if (use_tl_lmmse) {
            
        //     double prior_weight = 0.01 * Mt; 
        //     // double prior_weight = 0.001 * Mt; 
        //     double a0_tl = 50.0 * prior_weight; 
        //     double b0_tl = 1.0 * prior_weight;

        //     // double prior_weight = 0.01 * Mt; 
        //     // double b0_tl = 1.0 * prior_weight;
        //     // double a0_tl = gamma_tl * b0_tl;

        //     double tau2 = alpha2 / gam2; 

        //     if (use_maf_tl && !maf_pop1.empty() && !maf_pop2.empty()) {
                
        //         double s_diff_local = 0.0;
        //         std::vector<double> D_j(M, 0.0);
        //         for (int i = 0; i < M; i++) {
        //             double diff = maf_pop1[i] - maf_pop2[i];
        //             s_diff_local += (diff * diff);

        //             double err = x2_hat[i] - r_tl[i];
        //             D_j[i] = (err * err) + tau2; 
        //         }

        //         double s_diff_global = 0.0;
        //         MPI_Allreduce(&s_diff_local, &s_diff_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                
        //         double penalty_weight = (0.5 * s_diff_global) / (a0_tl - 1.0 + 0.5 * Mt);

        //         std::vector<double> hyper_candidates = {0.0, 0.000001, 0.0001, 0.01, 1.0, 10.0, 100.0, 1000.0};
                
        //         double best_hyper = 0.0;
        //         double best_base  = gamma_tl; 
        //         double min_objective = 1e30;

        //         for (double test_hyper : hyper_candidates) {
        //             double w_local = 0.0;
        //             for (int i = 0; i < M; i++) {
        //                 double diff = maf_pop1[i] - maf_pop2[i];
        //                 double w_i = std::exp(-test_hyper * (diff * diff));
        //                 w_local += w_i * D_j[i];
        //             }

        //             double w_global = 0.0;
        //             MPI_Allreduce(&w_local, &w_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                    
        //             double sum_w_D = w_global;
                    
        //             double objective = std::log(b0_tl + 0.5 * sum_w_D) + test_hyper * penalty_weight;

        //             if (rank == 0) {
        //                 std::cout << "GRID: hyper=" << test_hyper 
        //                         << " | log_err=" << std::log(b0_tl + 0.5 * sum_w_D)
        //                         << " | penalty=" << test_hyper * penalty_weight
        //                         << " | total=" << objective << std::endl;
        //             }

        //             if (objective < min_objective) {
        //                 min_objective = objective;
        //                 best_hyper = test_hyper;
        //                 best_base = (a0_tl - 1.0 + 0.5 * Mt) / (b0_tl + 0.5 * sum_w_D);
        //             }
        //         }

        //         gamma_tl = std::min(std::max(best_base, 1.0), 5000.0);
        //         // gamma_hyper = best_hyper;
        //         gamma_hyper/=10;

        //         if (rank == 0) {
        //             std::cout << "[TL-LMMSE MAF-EM] Updated Params -> gamma_base: " << gamma_tl  
        //                       << " | gamma_hyper: " << gamma_hyper << std::endl;
        //         }
        //     } 
        //     else {
        //         double tl_diff_sq_local = 0.0;
        //         for (int i = 0; i < M; i++) {
        //             double diff = x2_hat[i] - r_tl[i];
        //             tl_diff_sq_local += diff * diff;
        //         }
                
        //         double tl_diff_sq_global = 0.0;
        //         MPI_Allreduce(&tl_diff_sq_local, &tl_diff_sq_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

        //         double trace_Sigma = (alpha2 * Mt) / gam2; 

        //         double gamma_tl_new = (a0_tl - 1.0 + 0.5 * Mt) / (b0_tl + 0.5 * (tl_diff_sq_global + trace_Sigma));
        //         gamma_tl = std::min(std::max(gamma_tl_new, 1.0), 5000.0);

        //         if (rank == 0) {
        //             std::cout << "[TL-LMMSE Global-EM] Adaptive gamma_base updated: " << gamma_tl << std::endl;
        //         }
        //     }
        // }

        // =========================================================================
        // ---- ADAPTIVE TRANSFER PRECISION FOR MULTIPLE SOURCES
        //      gamma_tls[s] = one scalar transfer precision per source population
        // =========================================================================
        if (use_tl_lmmse) {

            const std::size_t nsrc = r_tls.size();

            double prior_weight = 0.01 * Mt;
            double a0_tl = 50.0 * prior_weight;
            double b0_tl = 1.0 * prior_weight;

            // Average posterior variance approximation.
            // This is the same approximation used in the old single-source block:
            // D_j = (x2_hat[j] - r_tl[j])^2 + tau2
            double tau2 = alpha2 / gam2;

            std::vector<double> gamma_tls_new(nsrc, 0.0);

            for (std::size_t s = 0; s < nsrc; ++s) {

                double E_local = 0.0;
                double quad_local = 0.0;
                double weight_sum_local = 0.0;

                for (int i = 0; i < M; ++i) {

                    double w_si = 1.0;

                    // Optional MAF-aware downweighting:
                    // target MAF is maf_pop1_target[i]
                    // source-s MAF is maf_pop2_sources[s][i]
                    if (use_maf_tl &&
                        !maf_pop1_target.empty() &&
                        !maf_pop2_sources.empty()) {

                        double maf_diff = maf_pop1_target[i] - maf_pop2_sources[s][i];
                        w_si = std::exp(-gamma_hyper * maf_diff * maf_diff);
                    }

                    double err = x2_hat[i] - r_tls[s][i];

                    // E_k contribution:
                    // sum_j w_{s,j} [ (x2_hat_j - r_source_sj)^2 + posterior_variance_j ]
                    //
                    // We approximate posterior_variance_j by tau2 = alpha2 / gam2,
                    // matching the old implementation.
                    E_local += w_si * (err * err + tau2);

                    // diagnostics only
                    quad_local += w_si * err * err;
                    weight_sum_local += w_si;
                }

                double E_global = 0.0;
                double quad_global = 0.0;
                double weight_sum_global = 0.0;

                MPI_Allreduce(&E_local, &E_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&quad_local, &quad_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                MPI_Allreduce(&weight_sum_local, &weight_sum_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

                // MAP-style update, matching your old code:
                // gamma = (a0 - 1 + P/2) / (b0 + E/2)
                double gamma_new = (a0_tl - 1.0 + 0.5 * Mt) / (b0_tl + 0.5 * E_global);

                // Keep the same clamp as the old single-source code.
                gamma_new = std::min(std::max(gamma_new, 1.0), 5000.0);

                gamma_tls_new[s] = gamma_new;

                if (rank == 0) {
                    std::cout << "[TL-LMMSE multi-source EM] source " << s
                            << ": gamma_old = " << gamma_tls[s]
                            << ", gamma_new = " << gamma_new
                            << ", E = " << E_global
                            << ", weighted_quad = " << quad_global
                            << ", weight_sum = " << weight_sum_global
                            << ", tau2 = " << tau2
                            << std::endl;
                }
            }

            // Updated gammas are used in the next VAMP iteration.
            gamma_tls = gamma_tls_new;
        }

        std::vector<double> x2_hat_m_r2 = x2_hat;
        for (int i0 = 0; i0 < x2_hat_m_r2.size(); i0++)
            x2_hat_m_r2[i0] = x2_hat_m_r2[i0] - r2[i0];

        if (auto_var_max_iter >= 1 && it > 2){
            double gam2_candidate = std::min( std::max(  1 / (1/eta2 + l2_norm2(x2_hat_m_r2, 1)/Mt), gamma_min ), gamma_max );
            gam2 = gamma_damp * gam2_candidate + (1.0 - gamma_damp) * gam2;
        }

        if (rank == 0) std::cout << "gam2 re-est = " << gam2 << std::endl;

        gam2s.push_back(gam2);
        
        // Extrinsic precision from the standard (proportional-sparsity) handoff identity.
        // This is what the MEAN update for r1 must use: substituting eta2 = gam2/alpha2
        // gives r1 = (x2_hat - alpha2*r2)/(1 - alpha2), which is exactly the GOAMP mean
        // message (Takeuchi, arXiv:2512.03326, Alg. 1 line 13). The mean/Onsager side is
        // identical between GVAMP and GOAMP, so it is deliberately left untouched here.
        double gam1_extrinsic = std::min( std::max( eta2 - gam2, gamma_min ), gamma_max );

        for (int i = 0; i < M; i++)
            r1[i] = (eta2 * x2_hat[i] - gam2 * r2[i]) / gam1_extrinsic;

        if (sublinear_var == 1){
            // Sublinear-sparsity variance message (Alg. 1 line 13):
            //   v^{x,t}_{A->B} = M ||x_A - x_{B->A}||^2 / ( N (1 - xi^x_{A,t})^2 ),
            // whose per-coordinate error is v/M, so the precision handed to the denoiser is
            //   gam1 = M / v = N (1 - alpha2)^2 / ||x2_hat - r2||^2,
            // with the paper's N = Mt (signal dimension) and xi^x_{A,t} = alpha2. Unlike
            // eta2 - gam2 this is an empirical estimate from the realised LMMSE residual
            // rather than the proportional-regime state-evolution identity, which is the
            // one variance message that genuinely differs in the sublinear limit (gam2's
            // update reduces to the GVAMP form exactly, since (M/N)*xi^x_{B,t} = alpha1).
            //
            // Assigned directly, with no damping: the sv=0 branch below assigns
            // gam1_extrinsic outright, so damping only this branch would vary two things
            // at once and make the A/B uninterpretable. Alg. 1's damping (lines 18-23)
            // acts on the x_{B->A}/v_{B->A} messages, not on this one, so undamped is
            // also the faithful reading.
            double resid_sq = l2_norm2(x2_hat_m_r2, 1);
            if (resid_sq > 0){
                double one_m_alpha2 = 1.0 - alpha2;
                double gam1_sublinear = (double) Mt * one_m_alpha2 * one_m_alpha2 / resid_sq;
                gam1 = std::min( std::max( gam1_sublinear, gamma_min ), gamma_max );

                if (rank == 0)
                    std::cout << "[sublinear gam1] extrinsic = " << gam1_extrinsic
                              << ", sublinear = " << gam1_sublinear
                              << ", used = " << gam1 << std::endl;
            } else {
                gam1 = gam1_extrinsic;
            }
        } else {
            gam1 = gam1_extrinsic;
        }

        if (rank == 0) std::cout << "gam1 = " << gam1 << std::endl;

        double se_dev1 = 0;
        for (int i0=0; i0<M; i0++)
            se_dev1 += (r1[i0]- scale*true_signal[i0])*(r1[i0]- scale*true_signal[i0]);
        double se_dev_total1 = 0;
        MPI_Allreduce(&se_dev1, &se_dev_total1, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        if (rank == 0) std::cout << "true gam1 = " << Mt / se_dev_total1 << std::endl; 

        updateNoisePrec(dataset);
        err_measures(dataset, 2);
        
        double end_lmmse_step = MPI_Wtime();
        if (rank == 0) std::cout << "lmmse step took "  << end_lmmse_step - start_lmmse_step << " seconds.\n";

        // stopping criteria
        std::vector<double> x1_hat_diff = x1_hat;
        for (int i0 = 0; i0 < x1_hat_diff.size(); i0++)
            x1_hat_diff[i0] = x1_hat_prev[i0] - x1_hat_diff[i0];

        if (it > 1 && sqrt( l2_norm2(x1_hat_diff, 1) / l2_norm2(x1_hat_prev, 1) ) < stop_criteria_thr){
            if (rank == 0) std::cout << "VAMP stopping criteria fulfilled with threshold = " << stop_criteria_thr << ".\n";
            break;
        }
        
        if (rank == 0){
            std::cout << "total iteration time = " << end_denoising - start_denoising + end_lmmse_step - start_lmmse_step << "\n";
            total_comp_time += end_denoising - start_denoising + end_lmmse_step - start_lmmse_step;
            std::cout << "total computation time so far = " << total_comp_time << "\n\n\n";
        }
    }

    if (store_pvals == 1){
        std::string filepath_out_pvals = out_dir + out_name + "_pvals.bin";
        std::vector< std::vector<double> > pvals = (*dataset).pvals_calc(std::vector< std::vector<double> > {z1}, y, std::vector< std::vector<double> > {x1_hat}, std::vector< std::string > {filepath_out_pvals});
        if (rank == 0) std::cout << "filepath_out_pvals = " << filepath_out_pvals << std::endl;

        if ((*dataset).get_bimfp() != ""){
            std::string filepath_out_pvals_LOCO = out_dir + out_name;
            std::vector< std::vector<double> > pvals_LOCO = (*dataset).pvals_calc_LOCO(std::vector< std::vector<double> > {z1}, y, std::vector< std::vector<double> > {x1_hat}, std::vector< std::string > {filepath_out_pvals_LOCO});
            if (rank == 0) std::cout << "filepath_out_pvals_LOCO = " << filepath_out_pvals_LOCO << std::endl;
        }
    }
    
    std::string filepath_out_gam1s = out_dir + out_name + "_gam1s.csv";
    store_vec_to_file(filepath_out_gam1s, gam1s);
    
    std::string filepath_out_gam2s = out_dir + out_name + "_gam2s.csv";
    store_vec_to_file(filepath_out_gam2s, gam2s);
    
    std::string filepath_out_R2trains = out_dir + out_name + "_R2trains.csv";
    store_vec_to_file(filepath_out_R2trains, R2trains);

    if (rank == 0){
        std::cout << "gam1s filepath_out is " << filepath_out_gam1s << "\n";
        std::cout << "gam2s filepath_out is " << filepath_out_gam2s << "\n";
        std::cout << "R2trains filepath_out is " << filepath_out_R2trains << "\n";
        int maxR2trainsIndex = std::max_element(R2trains.begin(),R2trains.end()) - R2trains.begin();
        std::cout << "index of max train R2 iteration = " << maxR2trainsIndex << std::endl;
    }

    MPI_Barrier(MPI_COMM_WORLD);
    return x1_hat_stored;          
}

double vamp::g1_transfer(double r1, double gam1, double r1_add, double gam1_add, double a_scale) {

    double lambda = 1 - probs[0];
    std::vector<double> variances(vars.begin() + 1, vars.end());
    std::vector<double> omegas(probs.begin() + 1, probs.end());
    
    for (int j = 0; j < omegas.size(); j++) 
        omegas[j] /= lambda;

    double sum_a_gam1s = a_scale * gam1 + (1-a_scale) * gam1_add;
    std::vector<double> sigma2_meta(variances.size());
    for (size_t i = 0; i < sigma2_meta.size(); ++i) 
        sigma2_meta[i] = 1.0 / (sum_a_gam1s + 1.0 / variances[i]);

    std::vector<double> mu_meta(variances.size());
    for (size_t i = 0; i < variances.size(); ++i) 
        mu_meta[i] = (r1 * gam1 * a_scale + r1_add * gam1_add * (1-a_scale)) * sigma2_meta[i];

    std::vector<double> ratio(mu_meta.size());
    std::transform(mu_meta.begin(), mu_meta.end(), sigma2_meta.begin(), ratio.begin(),
                   [](double mu, double sigma) { return (mu * mu) / sigma; } );

    int max_ind = std::distance(ratio.begin(), std::max_element(ratio.begin(), ratio.end()));

    std::vector<double> EXP(mu_meta.size());
    double max_mu_sq = mu_meta[max_ind] * mu_meta[max_ind];

    std::transform(mu_meta.begin(), mu_meta.end(), sigma2_meta.begin(), EXP.begin(),
                   [max_mu_sq, max_ind, &sigma2_meta](double mu, double sigma) {
                       return std::exp(0.5 * ( (mu * mu * sigma2_meta[max_ind] - max_mu_sq * sigma) /
                                              (sigma * sigma2_meta[max_ind]) ));
                   });

    double Num = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) {
        Num += omegas[i] * EXP[i] * mu_meta[i] * std::sqrt(sigma2_meta[i] / variances[i]);
    }
    Num *= lambda;

    double EXP2 = std::exp(-0.5 * (mu_meta[max_ind] * mu_meta[max_ind] / sigma2_meta[max_ind]));

    double sum_term = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) {
        sum_term += omegas[i] * EXP[i] * std::sqrt(sigma2_meta[i] / variances[i]);
    }
    
    double Den = (1 - lambda) * EXP2 + lambda * sum_term;
    return Num / Den;
}

double vamp::g1d_transfer(double r1, double gam1, double r1_add, double gam1_add, double a_scale) {

    double lambda = 1 - probs[0];
    std::vector<double> variances(vars.begin() + 1, vars.end());
    std::vector<double> omegas(probs.begin() + 1, probs.end());
    
    for (int j = 0; j < omegas.size(); j++) 
        omegas[j] /= lambda;

    double sum_a_gam1s = a_scale * gam1 + (1-a_scale) * gam1_add;
    std::vector<double> sigma2_meta(variances.size());
    for (size_t i = 0; i < sigma2_meta.size(); ++i) 
        sigma2_meta[i] = 1.0 / (sum_a_gam1s + 1.0 / variances[i]);

    std::vector<double> mu_meta(variances.size());
    for (size_t i = 0; i < variances.size(); ++i) 
        mu_meta[i] = (r1 * gam1 * a_scale + r1_add * gam1_add * (1-a_scale)) * sigma2_meta[i];

    std::vector<double> ratio(mu_meta.size());
    std::transform(mu_meta.begin(), mu_meta.end(), sigma2_meta.begin(), ratio.begin(),
                    [](double mu, double sigma) { return (mu * mu) / sigma; } );

    int max_ind = std::distance(ratio.begin(), std::max_element(ratio.begin(), ratio.end()));

    std::vector<double> EXP(mu_meta.size());
    double max_mu_sq = mu_meta[max_ind] * mu_meta[max_ind];

    std::transform(mu_meta.begin(), mu_meta.end(), sigma2_meta.begin(), EXP.begin(),
                    [max_mu_sq, max_ind, &sigma2_meta](double mu, double sigma) {
                        return std::exp(0.5 * ((mu * mu * sigma2_meta[max_ind] - max_mu_sq * sigma) /
                                                (sigma * sigma2_meta[max_ind])));
                    });

    double Num = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) {
        Num += omegas[i] * EXP[i] * mu_meta[i] * std::sqrt(sigma2_meta[i] / variances[i]);
    }
    Num *= lambda;

    double EXP2 = std::exp(-0.5 * (mu_meta[max_ind] * mu_meta[max_ind] / sigma2_meta[max_ind]));

    double sum_term = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) 
        sum_term += omegas[i] * EXP[i] * std::sqrt(sigma2_meta[i] / variances[i]);

    double Den = (1 - lambda) * EXP2 + lambda * sum_term;

    double DerNum = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) {
        DerNum += omegas[i] * EXP[i] * (mu_meta[i] * mu_meta[i] + sigma2_meta[i]) * a_scale * gam1 * std::sqrt(sigma2_meta[i] / variances[i]);
    }
    DerNum *= lambda;

    double DerDen = 0.0;
    for (size_t i = 0; i < omegas.size(); ++i) {
        DerDen += omegas[i] * mu_meta[i] * EXP[i] * a_scale * gam1 * std::sqrt(sigma2_meta[i] / variances[i]);
    }
    DerDen *= lambda;

    return (DerNum * Den - DerDen * Num) / (Den * Den);
}

double vamp::g1(double y, double gam1) { 
    
    double sigma = 1 / gam1;
    double eta_max = *(std::max_element(vars.begin(), vars.end()));
    double pk = 0, pkd = 0, val;

    if (sigma < 1e-10 && sigma > -1e-10) {
        return y;
    }

    for (int i = 0; i < probs.size(); i++){
        double expe_sum =  - 0.5 * pow(y,2) * ( eta_max - vars[i] ) / ( vars[i] + sigma ) / ( eta_max + sigma );
        double z = probs[i] / sqrt( vars[i] + sigma ) * exp( expe_sum );

        pk += z;
        z = z / ( vars[i] + sigma ) * y;
        pkd -= z; 
    }

    val = (y + sigma * pkd / pk);
    return val;
}

double vamp::g1d(double y, double gam1) { 
    
    double sigma = 1 / gam1;
    double eta_max = *std::max_element(vars.begin(), vars.end());
    double pk = 0, pkd = 0, pkdd = 0;
    
    if (sigma < 1e-10 && sigma > -1e-10) {
        return 1;
    }

    for (int i = 0; i < probs.size(); i++){
        double expe_sum = - 0.5 * pow(y,2) * ( eta_max - vars[i] ) / ( vars[i] + sigma ) / ( eta_max + sigma );
        double z = probs[i] / sqrt( vars[i] + sigma ) * exp( expe_sum );

        pk += z;
        z = z / ( vars[i] + sigma ) * y;
        pkd -= z;

        double z2 = z / ( vars[i] + sigma ) * y;
        pkdd += -probs[i] / pow( vars[i] + sigma, 1.5 ) * exp( expe_sum ) + z2;
    } 

    return (1 + sigma * ( pkdd / pk - pow( pkd / pk, 2) ) );
}

double vamp::g2d_onsager(double gam2, double tau, data* dataset) { 
    
    std::mt19937 rd{seed + (long unsigned int) (*dataset).get_S()}; 
    std::bernoulli_distribution bern(0.5);
    bern_vec = std::vector<double> (M, 0.0);

    for (int i = 0; i < M; i++)
        bern_vec[i] = (2*bern(rd) - 1) / sqrt(Mt);

    invQ_bern_vec = precondCG_solver(bern_vec, tau, 0, dataset, redglob); 
    double onsager = gam2 * inner_prod(bern_vec, invQ_bern_vec, 1); 

    return onsager;    
}

void vamp::updateNoisePrec(data* dataset){

    y = (*dataset).filter_pheno();  
    std::vector<double> temp = (*dataset).Ax(x2_hat.data());

    for (int i = 0; i < N; i++) 
        temp[i] -= y[i];
    
    double temp_norm2 = l2_norm2(temp, 0); 
    
    std::vector<double> trace_corr_vec_N;
    std::vector<double> trace_corr_vec_M;

    if (redglob == 1){
        trace_corr_vec_N = (*dataset).Ax(invQ_bern_vec.data(), SBglob, LBglob);
        trace_corr_vec_M = (*dataset).ATx(trace_corr_vec_N.data(), SBglob, LBglob);
    }
    else{
        trace_corr_vec_N = (*dataset).Ax(invQ_bern_vec.data());
        trace_corr_vec_M = (*dataset).ATx(trace_corr_vec_N.data());
    }
    
    double trace_corr = inner_prod(bern_vec, trace_corr_vec_M, 1) * Mt; 

    if (rank == 0){
        std::cout << "l2_norm2(temp) / N = " << temp_norm2 / N << "\n";
        std::cout << "trace_correction / N = " << trace_corr / N << "\n";
    }

    double gamw_candidate = (double) N / (temp_norm2 + trace_corr);
    gamw = gamw_damp * gamw_candidate + (1.0 - gamw_damp) * gamw;

    // gamw's implied noise variance (1/gamw) must not shrink below what a 95% heritability
    // bound allows, mirroring the cap already applied to the prior in updatePrior(). Without
    // this, gamw and the prior can inflate each other's overconfidence indefinitely: gamw has
    // no other bound, and the prior's h2 cap tracks gamw itself, so it never engages if gamw
    // is the one running away (observed on real data -- gamw climbing unbounded for iterations
    // with zero prior-rescale events, train R2 approaching 1 while validation R2 stayed near 0).
    double var_y = calc_stdev(y) * calc_stdev(y);
    double gamw_max = 1.0 / ( (1.0 - 0.95) * var_y );
    if (gamw > gamw_max){
        if (rank == 0)
            std::cout << "[gamw cap] gamw " << gamw << " -> " << gamw_max << std::endl;
        gamw = gamw_max;
    }
}

void vamp::updatePrior(int verbose = 1) {
    
    double noise_var = 1 / gam1;
    double lambda = 1 - probs[0];
    std::vector<double> omegas = probs;
    
    for (int j = 1; j < omegas.size(); j++) 
        omegas[j] /= lambda;
                   
    int it;
    for (it = 0; it < EM_max_iter; it++){

        double max_sigma = *std::max_element(vars.begin(), vars.end());
        std::vector<double> probs_prev = probs;
        std::vector<double> vars_prev = vars;
        std::vector< std::vector<double> > gammas;
        std::vector< std::vector<double> > beta;
        std::vector<double> pin(M, 0.0);
        std::vector<double> v;

        for (int i = 0; i < M; i++){
            std::vector<double> temp; 
            std::vector<double> temp_gammas;

            for (int j = 1; j < probs.size(); j++ ){
                double num = lambda * omegas[j] * exp( - pow(r1[i], 2) / 2 * (max_sigma - vars[j]) / (vars[j] + noise_var) / (max_sigma + noise_var) ) / sqrt(vars[j] + noise_var) / sqrt(2 * M_PI);
                double num_gammas = gam1 * r1[i] / ( 1 / vars[j] + gam1 );   

                temp.push_back(num);
                temp_gammas.push_back(num_gammas);
            }

            double sum_of_elems = std::accumulate(temp.begin(), temp.end(), decltype(temp)::value_type(0));
        
            for (int j = 0; j < temp.size(); j++ )
                temp[j] /= sum_of_elems;
            
            beta.push_back(temp);
            gammas.push_back(temp_gammas);
            pin[i] = 1 / ( 1 + (1-lambda) / sqrt(2 * M_PI * noise_var) * exp( - pow(r1[i], 2) / 2 * max_sigma / noise_var / (noise_var + max_sigma) ) / sum_of_elems );
        } 

        for (int j = 1; j < probs.size(); j++)
            v.push_back( 1.0 / ( 1.0 / vars[j] + gam1 ) ); 
        
        lambda = accumulate(pin.begin(), pin.end(), 0.0); 

        double lambda_total = 0;
        MPI_Allreduce(&lambda, &lambda_total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        lambda = lambda_total / Mt;
    
        for (int i = 0; i < M; i++){
            for (int j = 0; j < (beta[0]).size(); j++ ){
                gammas[i][j] = beta[i][j] * ( gammas[i][j] * gammas[i][j] + v[j] );
            }
        }

        double sum_of_pin = lambda_total;

        for (int j = 0; j < (beta[0]).size(); j++){ 
            double res = 0, res_gammas = 0;
            for (int i = 0; i < M; i++){
                res += beta[i][j] * pin[i];
                res_gammas += gammas[i][j] * pin[i];
            }

            double res_gammas_total = 0;
            double res_total = 0;
            MPI_Allreduce(&res_gammas, &res_gammas_total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(&res, &res_total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

            if (learn_vars == 1)
                vars[j+1] = res_gammas_total / res_total;
                
            omegas[j+1] = res_total / sum_of_pin;
            probs[j+1] = lambda * omegas[j+1];
        }

        probs[0] = 1 - lambda;
    
        double distance_probs = 0, norm_probs = 0;
        double distance_vars = 0, norm_vars = 0;

        for (int j = 0; j < probs.size(); j++){
            distance_probs += ( probs[j] - probs_prev[j] ) * ( probs[j] - probs_prev[j] );
            norm_probs += probs[j] * probs[j];
            distance_vars += ( vars[j] - vars_prev[j] ) * ( vars[j] - vars_prev[j] );
            norm_vars += vars[j] * vars[j];
        }
        
        double dist_probs = sqrt(distance_probs / norm_probs);
        double dist_vars = sqrt(distance_vars / norm_vars);

        if (verbose == 1 && rank == 0)
            std::cout << "it = " << it << ": dist_probs = " << dist_probs << " & dist_vars = " << dist_vars << std::endl;
            
        if ( dist_probs < EM_err_thr  && dist_vars < EM_err_thr )
            break;   
    }

    if (verbose == 1 && rank == 0)  
        std::cout << "Final number of prior EM iterations = " << std::min(it + 1, EM_max_iter) << " / " << EM_max_iter << std::endl;

    // merging close variances
    for (int j = 0; j < vars.size(); j++){
        for (int k = j+1; k < vars.size(); k++){

            double denom;
            if (vars[j] != 0)
                denom = std::min(vars[j], vars[k]);
            else
                denom = 1e-7;

            if ( abs(vars[j] - vars[k]) / denom < 5e-1 ){
                double sum2probs = probs[j] + probs[k];
                vars.erase(vars.begin() + k);
                probs.erase(probs.begin() + k);
                probs[j] = sum2probs;
                k--;
            }
        }
    }

    // vars are scaled by N, so the prior implies h2 = (Mt/N) * sum(probs*vars).
    // The EM above is unconstrained and can push this far above 1; rescale it back
    // onto the noise model's signal budget. One-sided: a small h2 is left untouched.
    //
    // Reverted from a fixed-ceiling variant (h2 capped at the run's starting gamw
    // rather than the live one): decoupling this from live gamw removed an
    // accidental stabilizer -- gamw itself started oscillating and val R2 collapsed
    // late in the run on 0.05%-causal simulations, and gamw's own independent cap
    // (see updateNoisePrec) did not catch it, since gamw was crashing toward zero,
    // not diverging upward. The live coupling also did not move the achievable peak
    // R2 or the best iteration (still 3-5) on the one case tested, so there was no
    // offsetting accuracy gain to justify the loss of stability. Kept here as the
    // known-safe default; see the config-grid and initialization experiments
    // (gvamp_conf.csv IDs 13-17) for the actual accuracy lever being tested instead.
    double S = 0.0;
    for (int j = 0; j < probs.size(); j++)
        S += probs[j] * vars[j];

    double h2_prior  = (double) Mt / (double) N * S;
    double h2_target = std::min( std::max( 1.0 - 1.0 / gamw, 1e-4 ), 0.95 );

    if (h2_prior > h2_target){
        double c = h2_target / h2_prior;

        int n_spike = 0;
        for (int j = 0; j < vars.size(); j++)
            if (vars[j] == 0) n_spike++;

        if (h2_proj == 1 && n_spike != 1 && rank == 0)
            std::cout << "[prior rescale] --h2-proj 1 needs exactly one zero-variance (spike) "
                      << "component, found " << n_spike << "; using variance scaling" << std::endl;

        if (h2_proj == 1 && n_spike == 1){
            // Sparsity-aware projection (--h2-proj 1). Scaling every slab variance by c (the
            // default below) keeps the learned mixture as dense as the EM made it and shrinks
            // each effect instead -- in a sparse architecture that moves the prior away from
            // "few large effects", the opposite of what the data calls for. Here the non-null
            // weights are scaled by c and the removed mass goes to the spike, so the learned
            // slab variances are kept and only the density drops. h2 lands exactly on target
            // because the spike carries zero variance (S has no contribution from it), and
            // the result is always a valid mixture: 0 < c < 1 keeps every weight in [0, 1].
            double nonnull = 0.0;
            for (int j = 0; j < probs.size(); j++){
                if (vars[j] > 0){
                    probs[j] *= c;
                    nonnull += probs[j];
                }
            }
            for (int j = 0; j < probs.size(); j++)
                if (vars[j] == 0)
                    probs[j] = 1.0 - nonnull;   // the merge step above leaves one spike, at 0

            if (rank == 0)
                std::cout << "[prior rescale] h2 " << h2_prior << " -> " << h2_target
                          << " (non-null weight scale " << c << ", spike weight "
                          << 1.0 - nonnull << ")" << std::endl;
        }
        else {
            for (int j = 0; j < vars.size(); j++)
                vars[j] *= c;

            if (rank == 0)
                std::cout << "[prior rescale] h2 " << h2_prior << " -> " << h2_target
                          << " (scale " << c << ")" << std::endl;
        }
    }
}

std::vector<double> vamp::lmmse_mult(std::vector<double> v, double tau, data* dataset, int red){ 

    if (v == std::vector<double>(M, 0.0))
        return std::vector<double>(M, 0.0);

    std::vector<double> res(M, 0.0);

    if (red == 0){
        size_t phen_size = 4 * (*dataset).get_mbytes();
        std::vector<double> res_temp(phen_size, 0.0);
        res_temp = (*dataset).Ax(v.data());
        res = (*dataset).ATx(res_temp.data());
    } 
    else {
        size_t phen_size = 4 * LBglob;
        std::vector<double> res_temp(phen_size, 0.0);
        res_temp = (*dataset).Ax(v.data(), SBglob, LBglob);
        res = (*dataset).ATx(res_temp.data(), SBglob, LBglob);
    }

    for (int i = 0; i < M; i++){
        res[i] *= tau;
        res[i] += gam2 * v[i];

        if (use_tl_lmmse && gamma_tl_vec.size() > 0) {
            res[i] += gamma_tl_vec[i] * v[i];
        }
    }

    return res;
}

std::vector<double> vamp::precondCG_solver(std::vector<double> v, double tau, int denoiser, data* dataset, int red){
    std::vector<double> mu(M, 0.0);
    return precondCG_solver(v, mu, tau, denoiser, dataset, red);
}

std::vector<double> vamp::precondCG_solver(std::vector<double> v, std::vector<double> mu_start, double tau, int denoiser, data* dataset, int red){

    std::vector<double> diag(M, 1.0);

    for (int j=0; j<M; j++){
        diag[j] = tau * (N-1) / N + gam2;

        if (use_tl_lmmse && gamma_tl_vec.size() > 0) {
            diag[j] += gamma_tl_vec[j];
        }
    }
         
    std::vector<double> mu = mu_start;
    std::vector<double> d;
    std::vector<double> r = lmmse_mult(mu, tau, dataset, red);

    for (int i0=0; i0<M; i0++)
        r[i0] = v[i0] - r[i0];
    
    std::vector<double> z(M, 0.0);

    std::transform (r.begin(), r.end(), diag.begin(), z.begin(), std::divides<double>());

    std::vector<double> p = z;
    std::vector<double> Apalpha(M, 0.0);
    std::vector<double> palpha(M, 0.0);

    double alpha, beta;
    double prev_onsager = 0;

    for (int i = 0; i < CG_max_iter; i++){

        d = lmmse_mult(p, tau, dataset, red);
        alpha = inner_prod(r, z, 1) / inner_prod(d, p, 1);
        
        for (int j = 0; j < M; j++)
            palpha[j] = alpha * p[j];

        std::transform (mu.begin(), mu.end(), palpha.begin(), mu.begin(), std::plus<double>());

        if (denoiser == 0){
            double onsager = gam2 * inner_prod(v, mu, 1);
            double rel_err;

            if (onsager != 0)
                rel_err = abs( (onsager - prev_onsager) / onsager ); 
            else
                rel_err = 1;

            if (rel_err < 1e-8)
                break;

            prev_onsager = onsager;

            if (rank == 0)
                std::cout << "[CG onsager] it = " << i << ": relative error for onsager is " << std::setprecision(10) << rel_err << std::endl;
        }

        for (int j = 0; j < p.size(); j++)
            Apalpha[j] = d[j] * alpha;

        beta = pow(inner_prod(r, z, 1), -1);

        std::transform (r.begin(), r.end(), Apalpha.begin(), r.begin(), std::minus<double>());
        std::transform (r.begin(), r.end(), diag.begin(), z.begin(), std::divides<double>());

        beta *= inner_prod(r, z, 1);

        for (int j = 0; j < p.size(); j++)
            p[j] = z[j] + beta * p[j];

        double norm_v = sqrt(l2_norm2(v, 1));
        double norm_z = sqrt(l2_norm2(z, 1));
        double rel_err = sqrt( l2_norm2(r, 1) ) / norm_v;
        double norm_mu = sqrt( l2_norm2(mu, 1) );
        double err_tol = 1e-5;

        if (rank == 0)
            std::cout << "[CG] it = " << i << ": ||r_it|| / ||RHS|| = " << std::setprecision(10) << rel_err << ", ||x_it|| = " << norm_mu << ", ||z|| / ||RHS|| = " <<  norm_z /  norm_v << std::endl;

        if (rel_err < err_tol) 
            break;
    }
    
    if (denoiser == 1)
        mu_CG_last = mu;

    return mu;
}

void vamp::err_measures(data *dataset, int ind){

    double scale = 1.0 / (double) N;
    
    if (ind == 1){
        double corr = inner_prod(x1_hat, true_signal, 1) / sqrt( l2_norm2(x1_hat, 1) * l2_norm2(true_signal, 1) );
        if ( rank == 0 )
            std::cout << "correlation x1_hat = " << corr << std::endl;  

        double l2_norm2_x1_hat = l2_norm2(x1_hat, 1);
        double l2_norm2_true_signal = l2_norm2(true_signal, 1);
    }
    else if (ind == 2){
        double corr_2 = inner_prod(x2_hat, true_signal, 1) / sqrt( l2_norm2(x2_hat, 1) * l2_norm2(true_signal, 1) );
        if (rank == 0)
            std::cout << "correlation x2_hat = " << corr_2 << std::endl;

        double l2_norm2_x2_hat = l2_norm2(x2_hat, 1);
        double l2_norm2_true_signal = l2_norm2(true_signal, 1);
    }

    std::vector<double> temp(M, 0.0);
    double l2_norm2_xhat;

    if (ind == 1){
        for (int i = 0; i< M; i++)
            temp[i] = sqrt(scale) * x1_hat[i] - true_signal[i];
        l2_norm2_xhat = l2_norm2(x1_hat, 1) * scale;
    }
    else if (ind == 2){
        for (int i = 0; i< M; i++)
            temp[i] = sqrt(scale) * x2_hat[i] - true_signal[i];
        l2_norm2_xhat = l2_norm2(x2_hat, 1) * scale;
    }

    double l2_signal_err = sqrt( l2_norm2(temp, 1) / l2_norm2(true_signal, 1) );
    if (rank == 0) std::cout << "l2 signal error = " << l2_signal_err << std::endl;
    
    size_t phen_size = 4 * (*dataset).get_mbytes();
    std::vector<double> tempNest(phen_size, 0.0);
    std::vector<double> tempNtrue(phen_size, 0.0);

    if (redglob == 0){
        y = (*dataset).filter_pheno();

        std::vector<double> Axest;
        if (ind == 1)
            Axest = (z1.size() > 0) ? z1 : (*dataset).Ax(x1_hat.data());
        else if (ind == 2)
            Axest = (*dataset).Ax(x2_hat.data());

        for (int i = 0; i < N; i++){ 
            tempNest[i] = -Axest[i] + y[i];
        }

        double l2_pred_err = sqrt(l2_norm2(tempNest, 0) / l2_norm2(y, 0));
        if (rank == 0) std::cout << "l2 prediction error = " << l2_pred_err << std::endl;

        double R2 = 1 - l2_pred_err * l2_pred_err;
        R2trains.push_back(R2);

        if (rank == 0) std::cout << "R2 = " << R2 << std::endl;
    }
    else {
        y = (*dataset).filter_pheno();
        std::vector<double> y_filt(phen_size, 0.0);

        std::vector<double> Axest;
        if (ind == 1)
            Axest = (z1.size() > 0) ? z1 : (*dataset).Ax(x1_hat.data(), SBglob, LBglob);
        else if (ind == 2)
            Axest = (*dataset).Ax(x2_hat.data(), SBglob, LBglob);

        for (int i = SBglob; i < SBglob + LBglob; i++){ 
            for (int k=0; k<4; k++){
                tempNest[4*i + k] = -Axest[4*i + k] + y[4*i + k];
                y_filt[4*i+k] = y[4*i+k];
            }
        }

        double l2_pred_err = sqrt(l2_norm2(tempNest, 0) / l2_norm2(y_filt, 0));
        if (rank == 0) std::cout << "l2 prediction error = " << l2_pred_err << std::endl;

        double R2 = 1 - l2_pred_err * l2_pred_err;
        if (rank == 0) std::cout << "R2 = " << R2 << std::endl;
    }
    
    if (rank == 0) std::cout << "prior variances = ";
    for (int i = 0; i < vars.size(); i++)
        if (rank == 0) std::cout << vars[i] << ' ';

    if (rank == 0) {
        std::cout << "\nprior probabilities = ";
    }
    for (int i = 0; i < probs.size(); i++)
        if (rank == 0) std::cout << probs[i] << ' ';

    if (rank == 0){
        std::cout << "\ngamw = " << gamw << std::endl;
    }
}