#pragma once
#include <string>
#include <vector>

class Options {

public:
    Options() = default; // the compiler automatically generates the default constructor if it does not declare its own
    Options(int argc, char** argv) {
        read_command_line_options(argc, argv);
        check_options();
    }

    void read_command_line_options(int argc, char** argv);

    std::string get_bed_file() const { return bed_file; }
    std::string get_bed_file_test() const { return bed_file_test; }
    std::string get_bim_file() const { return bim_file; }
    std::string get_estimate_file() const { return estimate_file; }
    std::string get_cov_estimate_file() const { return cov_estimate_file; }
    std::string get_cov_file() const { return cov_file; }
    std::string get_freeze_index_file() const { return freeze_index_file; }
    std::string get_r1_add_info_file() const { return r1_add_info_file; }

    std::string get_out_dir() const { return out_dir; }
    std::string get_out_name() const { return out_name; }
    std::string get_model() const { return model; }
    std::string get_run_mode() const { return run_mode; }
    std::string get_scheduler() const { return scheduler; }

    double get_stop_criteria_thr() const { return stop_criteria_thr; }
    double get_EM_err_thr() const { return EM_err_thr; }
    double get_rho() const { return rho; }
    double get_probit_var() const { return probit_var; }
    double get_a_scale() const { return a_scale; }
    
    unsigned int get_EM_max_iter() const { return EM_max_iter; }
    unsigned int get_CG_max_iter() const { return CG_max_iter; }
    unsigned int get_Mt()  const { return Mt; }
    unsigned int get_Mt_test()  const { return Mt_test; }
    unsigned int get_N() const { return N; }
    unsigned int get_N_test() const { return N_test; }
    unsigned int get_num_mix_comp() const { return num_mix_comp; }
    unsigned int get_use_lmmse_damp() const { return use_lmmse_damp; }
    unsigned int get_use_XXT_denoiser() const { return use_XXT_denoiser; } 
    unsigned int get_store_pvals() const { return store_pvals; }
    unsigned int get_CV() const { return CV; }
    unsigned int get_C() const { return C; }
    unsigned int get_seed() const {return seed;}
    unsigned int get_redglob() const { return redglob; }
    unsigned int get_learn_vars() const { return learn_vars; }
    unsigned int get_init_est() const { return init_est; }
    unsigned int get_use_freeze() const { return use_freeze; }
    unsigned int get_a_scale_start_iter() const { return a_scale_start_iter; }
    double get_h2() const { return h2; }
    double get_alpha_scale() const { return alpha_scale; }
    double get_gamw_init() const { return gamw_init; }
    double get_gam1_init() const { return gam1_init; }
    double get_gam1_add_info() const { return gam1_add_info; }
    double get_gamma_damp() const { return gamma_damp; }
    double get_gamw_damp() const { return gamw_damp >= 0 ? gamw_damp : gamma_damp; }
    unsigned int get_sublinear_var() const { return sublinear_var; }
    unsigned int get_h2_proj() const { return h2_proj; }
    unsigned int get_tl_mask_missing() const { return tl_mask_missing; }
    unsigned int get_use_maf_tl() const { return use_maf_tl; }
    double get_gamma_hyper() const { return gamma_hyper; }

    unsigned int get_use_tl_lmmse() const { return use_tl_lmmse; }

    // Multi-source TL getters
    const std::vector<double>& get_gamma_tls() const { return gamma_tls; }
    const std::vector<std::string>& get_r_tl_files() const { return r_tl_files; }

    std::string get_maf_pop1_file() const { return maf_pop1_file; }
    const std::vector<std::string>& get_maf_pop2_files() const { return maf_pop2_files; }

    // Backward-compatible single-source getters.
    // These return the first entry if multiple were supplied.
    double get_gamma_tl() const {
        return gamma_tls.empty() ? 0.0 : gamma_tls.front();
    }

    std::string get_r_tl_file() const {
        return r_tl_files.empty() ? "" : r_tl_files.front();
    }

    std::vector<double> get_vars() const { return vars; } 
    std::vector<double> get_probs() const { return probs; }
    std::vector<int> get_test_iter_range() const { return test_iter_range; }

    const std::vector<std::string>& get_phen_files() const { return phen_files; }
    const std::vector<std::string>& get_phen_files_test() const { return phen_files_test; }
    const std::vector<std::string>& get_true_signal_files() const { return true_signal_files; }

    void list_phen_files() const;
    int  count_phen_files() const { return phen_files.size(); }
    int  count_phen_files_test() const { return phen_files_test.size(); }

    unsigned int get_iterations() const { return iterations; }

    void set_probit_var(double v) { probit_var = v; }


private:
    std::string bed_file = "";
    std::string bed_file_test = "";
    std::string estimate_file = "";
    std::string r1_add_info_file = "";
    std::string freeze_index_file = "";
    std::string cov_estimate_file = "";
    std::string cov_file = "";
    std::string run_mode = "";
    std::string bim_file = "";
    std::string out_dir = "";
    std::string out_name = "";
    std::string model = "linear";
    std::string scheduler= "";

    double stop_criteria_thr = 1e-4;
    double EM_err_thr = 1e-2;
    unsigned int EM_max_iter = 2;
    unsigned int CG_max_iter = 60;
    unsigned int Mt;
    unsigned int N;
    unsigned int N_test;
    unsigned int Mt_test;
    unsigned int num_mix_comp;
    unsigned int store_pvals = 0;
    unsigned int use_lmmse_damp = 0;
    unsigned int use_XXT_denoiser = 0;
    unsigned int use_freeze = 0;
    unsigned int learn_vars = 1;
    unsigned int seed = 1;
    double alpha_scale = 1.0; 
    unsigned int CV;
    unsigned int redglob = 0;
    unsigned int C = 0;
    unsigned int init_est = 0;
    unsigned int a_scale_start_iter =0;
    double probit_var = 1;
    double gamw_init;
    double gam1_init = -1;
    double gamma_damp = 1;
    double gamw_damp = -1; // -1 sentinel: fall back to gamma_damp if --gamma-damp-gamw not passed
    // 0 = standard proportional-regime gam1 (exact current behaviour). 1 = sublinear-sparsity
    // variance message for gam1 (Takeuchi, arXiv:2512.03326, Alg. 1 line 13). See vamp.cpp.
    unsigned int sublinear_var = 0;
    // How updatePrior() enforces the h2 cap when the learned prior implies more heritability
    // than the noise model allows. 0 = scale every slab variance down (exact current
    // behaviour). 1 = sparsity-aware projection: scale the non-null mixture weights down and
    // return the removed mass to the spike, keeping slab variances as learned. See vamp.cpp.
    unsigned int h2_proj = 0;
    // 1 = in the TL-LMMSE combination, skip source ancestries that carry no genotype data
    // at a SNP on the joint union panel, instead of letting them contribute a confident
    // zero. Default on: the old behaviour is a bug, not a modelling choice.
    unsigned int tl_mask_missing = 1;
    // MAF-difference re-weighting of TL sources: w_si = exp(-gamma_hyper * (maf_t - maf_s)^2).
    // Default OFF. It was hardcoded on with gamma_hyper=200, but read_maf_from_frq's failbit
    // bug made every MAF 0, so w_si was identically 1 in every run to date -- i.e. off in
    // practice. Defaulting to 0 preserves that actual behaviour; enabling it is a modelling
    // change to be evaluated on its own, not a side effect of fixing the reader.
    unsigned int use_maf_tl = 0;
    double gamma_hyper = 200.0;
    double gam1_add_info = 1;
    double a_scale = 1;

    std::vector<double> vars;
    std::vector<double> probs;
    std::vector<int> test_iter_range = std::vector<int>(2, -1);

    double rho = 0.15;
    double h2 = -1;
    unsigned int iterations = 1;

    void fail_if_last(char** argv, const int i);
    std::vector<std::string> phen_files;
    std::vector<std::string> phen_files_test;
    std::vector<std::string> true_signal_files;

    unsigned int use_tl_lmmse = 0;        // 0 = classic VAMP, 1 = TL-LMMSE

    std::vector<double> gamma_tls;        // one gamma per TL source
    std::vector<std::string> r_tl_files;  // one beta_TL file per TL source

    std::string maf_pop1_file = "";           // one target MAF file
    std::vector<std::string> maf_pop2_files;  // one source MAF file per TL source  

    void check_options();
};