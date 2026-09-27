#include "options.hpp"
#include <iostream>
#include <cstring>
#include <sstream>
#include <iostream>
#include <fstream>
#include <cassert>
#include <regex>
#include <mpi.h>
#include <boost/algorithm/string/trim.hpp> // -> module load boost 
#include <experimental/filesystem>

namespace fs = std::experimental::filesystem;

static std::string trim_copy(const std::string& s) {
    const std::size_t begin = s.find_first_not_of(" \t\n\r");
    if (begin == std::string::npos) return "";

    const std::size_t end = s.find_last_not_of(" \t\n\r");
    return s.substr(begin, end - begin + 1);
}

static std::vector<std::string> split_csv_strings(const std::string& input) {
    std::vector<std::string> out;
    std::stringstream ss(input);
    std::string item;

    while (std::getline(ss, item, ',')) {
        item = trim_copy(item);
        if (!item.empty())
            out.push_back(item);
    }

    return out;
}

static std::vector<double> split_csv_doubles(const std::string& input) {
    std::vector<double> out;
    std::stringstream ss(input);
    std::string item;

    while (std::getline(ss, item, ',')) {
        item = trim_copy(item);
        if (!item.empty())
            out.push_back(std::stod(item));
    }

    return out;
}

// Function to parse command line options
void Options::read_command_line_options(int argc, char** argv) {

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    std::stringstream ss;
    ss << "\nardyh command line options:\n";

    for (int i=1; i<argc; ++i) {

        // std::cout << "input string = '" << argv[i] << "'"<< std::endl;

        if (!strcmp(argv[i], "--bed-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            bed_file = argv[++i];
            ss << "--bed-file " << bed_file << "\n";
        }
        else if (!strcmp(argv[i], "--cov-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            cov_file = argv[++i];
            ss << "--cov-file " << cov_file << "\n";
        }
        else if (!strcmp(argv[i], "--bed-file-test")) {
            if (i == argc - 1) fail_if_last(argv, i);
            bed_file_test = argv[++i];
            ss << "--bed-file-test " << bed_file_test << "\n";
        }
        else if (!strcmp(argv[i], "--estimate-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            estimate_file = argv[++i];
            ss << "--estimate-file " << estimate_file << "\n";
        }
        else if (!strcmp(argv[i], "--scheduler")) {
            if (i == argc - 1) fail_if_last(argv, i);
            scheduler = argv[++i];
            ss << "--scheduler " << scheduler << "\n";
        }
        else if (!strcmp(argv[i], "--r1-add-info-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            r1_add_info_file = argv[++i];
            ss << "--r1-add-info-file " << r1_add_info_file << "\n";
        }
        else if (!strcmp(argv[i], "--freeze-index-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            freeze_index_file = argv[++i];
            ss << "--freeze-index-file " << estimate_file << "\n";
        }
        else if (!strcmp(argv[i], "--cov-estimate-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            cov_estimate_file = argv[++i];
            ss << "--cov-estimate-file " << cov_estimate_file << "\n";
        }
        else if (!strcmp(argv[i], "--use-tl-lmmse")) {
            if (i == argc - 1) fail_if_last(argv,i);
            if (atoi(argv[i+1]) < 0) {
                std::cout << "FATAL  : option --use-tl-lmmse must be 0/1!\n";
                exit(EXIT_FAILURE);
            }
            use_tl_lmmse = (unsigned int) atoi(argv[++i]);
            ss << "--use-tl-lmmse " << use_tl_lmmse << "\n";
        }
        else if (!strcmp(argv[i], "--gamma-tl")) {
            if (i == argc - 1) fail_if_last(argv, i);

            std::string cslist = argv[++i];
            gamma_tls = split_csv_doubles(cslist);

            if (gamma_tls.empty()) {
                std::cout << "FATAL  : option --gamma-tl received an empty list.\n";
                exit(EXIT_FAILURE);
            }

            for (double g : gamma_tls) {
                if (g < 0.0) {
                    std::cout << "FATAL  : all --gamma-tl values must be non-negative.\n";
                    exit(EXIT_FAILURE);
                }
            }

            ss << "--gamma-tl " << cslist << "\n";
        }
        else if (!strcmp(argv[i], "--r-tl-file")) {
            if (i == argc - 1) fail_if_last(argv, i);

            std::string cslist = argv[++i];
            r_tl_files = split_csv_strings(cslist);

            if (r_tl_files.empty()) {
                std::cout << "FATAL  : option --r-tl-file received an empty list.\n";
                exit(EXIT_FAILURE);
            }

            for (const std::string& filepath : r_tl_files) {
                std::ifstream f(filepath);
                if (!f.is_open()) {
                    std::cout << "FATAL  : TL file " << filepath << " not found.\n";
                    exit(EXIT_FAILURE);
                }
            }

            ss << "--r-tl-file " << cslist << "\n";
        }
        else if (!strcmp(argv[i], "--run-mode")) {
            if (i == argc - 1) fail_if_last(argv, i);
            run_mode = argv[++i];
            ss << "--run-mode " << run_mode << "\n";
        }
        else if (!strcmp(argv[i], "--maf-pop1-file")) {
            if (i == argc - 1) fail_if_last(argv, i);

            maf_pop1_file = argv[++i];

            std::ifstream f(maf_pop1_file);
            if (!f.is_open()) {
                std::cout << "FATAL  : target MAF file " << maf_pop1_file << " not found.\n";
                exit(EXIT_FAILURE);
            }

            ss << "--maf-pop1-file " << maf_pop1_file << "\n";
        }
        else if (!strcmp(argv[i], "--maf-pop2-file")) {
            if (i == argc - 1) fail_if_last(argv, i);

            std::string cslist = argv[++i];
            maf_pop2_files = split_csv_strings(cslist);

            if (maf_pop2_files.empty()) {
                std::cout << "FATAL  : option --maf-pop2-file received an empty list.\n";
                exit(EXIT_FAILURE);
            }

            for (const std::string& filepath : maf_pop2_files) {
                std::ifstream f(filepath);
                if (!f.is_open()) {
                    std::cout << "FATAL  : MAF pop2 file " << filepath << " not found.\n";
                    exit(EXIT_FAILURE);
                }
            }

            ss << "--maf-pop2-file " << cslist << "\n";
        }
        // List of phenotype files to read; comma separated if more than one.
        else if (!strcmp(argv[i], "--phen-files")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--phen-files " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string filepath;
            while (getline(sslist, filepath, ',')) {
                std::ifstream phen_file(filepath);
                if (phen_file.is_open()) {
                    phen_file.close();
                    phen_files.push_back(filepath);
                } else {
                    std::cout << "FATAL: file " << filepath << " not found\n";
                    exit(EXIT_FAILURE);
                }
            }
        }
        else if (!strcmp(argv[i], "--true-signal-files")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--true-signal-files " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string filepath;
            while (getline(sslist, filepath, ',')) {
                std::ifstream true_signal_file(filepath);
                if (true_signal_file.is_open()) {
                    true_signal_file.close();
                    true_signal_files.push_back(filepath);
                } else {
                    std::cout << "FATAL: file " << filepath << " not found\n";
                    exit(EXIT_FAILURE);
                }
            }
        }
        else if (!strcmp(argv[i], "--phen-files-test")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--phen-files-test " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string filepath;
            while (getline(sslist, filepath, ',')) {
                std::ifstream phen_file_test(filepath);
                if (phen_file_test.is_open()) {
                    phen_file_test.close();
                    phen_files_test.push_back(filepath);
                } else {
                    std::cout << "FATAL: file " << filepath << " not found\n";
                    exit(EXIT_FAILURE);
                }
            }
        }
        else if (!strcmp(argv[i], "--vars")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--vars " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string value;
            while (getline(sslist, value, ',')) {
                vars.push_back(atof(value.c_str()));
            }
        }
        else if (!strcmp(argv[i], "--probs")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--probs " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string value;
            while (getline(sslist, value, ',')) {
                probs.push_back(atof(value.c_str()));
            }
        }
        else if (!strcmp(argv[i], "--test-iter-range")) {
            if (i == argc - 1) fail_if_last(argv, i);
            std::string cslist = argv[++i];
            ss << "--test-iter-range " << cslist << "\n";
            std::stringstream sslist(cslist);
            std::string value;
            int nit = 0;
            while (getline(sslist, value, ',')) {
                test_iter_range[nit] = atoi(value.c_str());
                nit++;
            }
        }
        else if (!strcmp(argv[i], "--use-lmmse-damp")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --use-lmmse-damp has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            use_lmmse_damp = (unsigned int) atoi(argv[++i]);
            ss << "--use-lmmse-damp " << use_lmmse_damp << "\n";
        }
        else if (!strcmp(argv[i], "--use-freeze")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --use-freeze has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            use_freeze = (unsigned int) atoi(argv[++i]);
            ss << "--use-freeze " << use_freeze << "\n";
        }
        else if (!strcmp(argv[i], "--seed")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --seed has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            seed = (unsigned int) atoi(argv[++i]);
            ss << "--seed " << seed << "\n";
        }
        else if (!strcmp(argv[i], "--learn-vars")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --learn-vars has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            learn_vars = (unsigned int) atoi(argv[++i]);
            ss << "--learn-vars " << learn_vars << "\n";
        }
        else if (!strcmp(argv[i], "--a-scale-start-iter")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --a-scale-start-iter has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            a_scale_start_iter = (unsigned int) atoi(argv[++i]);
            ss << "--a-scale-start-iter " << a_scale_start_iter << "\n";
        }
        else if (!strcmp(argv[i], "--use-XXT-denoiser")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --use-XXT-denoiser has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            use_XXT_denoiser = (unsigned int) atoi(argv[++i]);
            ss << "--use-XXT-denoiser " << use_XXT_denoiser << "\n";
        }
        else if (!strcmp(argv[i], "--iterations")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --iterations has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            iterations = (unsigned int) atoi(argv[++i]);
            ss << "--iterations " << iterations << "\n";
        }
        else if (!strcmp(argv[i], "--num-mix-comp")) {
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --num-mix-comp has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            num_mix_comp = (unsigned int) atoi(argv[++i]);
            ss << "--num-mix-comp " << num_mix_comp << "\n";
        } 
        else if (!strcmp(argv[i], "--store-pvals")){
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --store_pvals has to be an integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            store_pvals = (unsigned int) atoi(argv[++i]);
            ss << "--store-pvals " << store_pvals << "\n";
        }
        else if (!strcmp(argv[i], "--red")){
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --red has to be an integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            redglob = (unsigned int) atoi(argv[++i]);
            ss << "--red " << redglob << "\n";
        }
        else if (!strcmp(argv[i], "--init-est")){
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --init-est has to be an integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            init_est = (unsigned int) atoi(argv[++i]);
            ss << "--init-est " << init_est << "\n";
        }
        else if (!strcmp(argv[i], "--out-dir")) {
            if (i == argc - 1) fail_if_last(argv, i);
            out_dir = argv[++i];
            fs::path pod = out_dir;
            if (!fs::exists(pod)) {
                fs::create_directory(pod);
            }
            ss << "--out-dir " << out_dir << "\n";
        }   
        else if (!strcmp(argv[i], "--out-name")) {
            if (i == argc - 1) fail_if_last(argv, i);
            out_name = argv[++i];
            ss << "--out-name " << out_name << "\n";
        }
        else if (!strcmp(argv[i], "--model")) {
            if (i == argc - 1) fail_if_last(argv, i);
            model = argv[++i];
            ss << "--model " << model << "\n";
        }
        else if (!strcmp(argv[i], "--bim-file")) {
            if (i == argc - 1) fail_if_last(argv, i);
            bim_file = argv[++i];
            ss << "--bim-file " << bim_file << "\n";

        } 
        else if (!strcmp(argv[i], "--stop-criteria-thr")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            stop_criteria_thr = atof(argv[++i]);
            ss << "--stop-criteria-thr " << stop_criteria_thr << "\n";
        }
        else if (!strcmp(argv[i], "--EM-err-thr")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            EM_err_thr = atof(argv[++i]);
            ss << "--EM-err-thr " << EM_err_thr << "\n";
        }
        else if (!strcmp(argv[i], "--alpha-scale")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            alpha_scale = atof(argv[++i]);
            ss << "--alpha-scale " << alpha_scale << "\n";
        }
        else if (!strcmp(argv[i], "--rho")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            rho = atof(argv[++i]);
            ss << "--rho " << rho << "\n";
        }
        else if (!strcmp(argv[i], "--use-maf-tl")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            int v = atoi(argv[++i]);
            if (v != 0 && v != 1) {
                std::cout << "FATAL  : option --use-maf-tl must be 0/1!\n";
                exit(EXIT_FAILURE);
            }
            use_maf_tl = (unsigned int) v;
            ss << "--use-maf-tl " << use_maf_tl << "\n";
        }
        else if (!strcmp(argv[i], "--gamma-hyper")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gamma_hyper = atof(argv[++i]);
            if (gamma_hyper < 0.0) {
                std::cout << "FATAL  : option --gamma-hyper must be non-negative!\n";
                exit(EXIT_FAILURE);
            }
            ss << "--gamma-hyper " << gamma_hyper << "\n";
        }
        else if (!strcmp(argv[i], "--tl-mask-missing")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            int v = atoi(argv[++i]);
            if (v != 0 && v != 1) {
                std::cout << "FATAL  : option --tl-mask-missing must be 0/1!\n";
                exit(EXIT_FAILURE);
            }
            tl_mask_missing = (unsigned int) v;
            ss << "--tl-mask-missing " << tl_mask_missing << "\n";
        }
        else if (!strcmp(argv[i], "--sublinear-var")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            int v = atoi(argv[++i]);
            if (v != 0 && v != 1) {
                std::cout << "FATAL  : option --sublinear-var must be 0/1!\n";
                exit(EXIT_FAILURE);
            }
            sublinear_var = (unsigned int) v;
            ss << "--sublinear-var " << sublinear_var << "\n";
        }
        else if (!strcmp(argv[i], "--h2-proj")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            int v = atoi(argv[++i]);
            if (v != 0 && v != 1) {
                std::cout << "FATAL  : option --h2-proj must be 0/1!\n";
                exit(EXIT_FAILURE);
            }
            h2_proj = (unsigned int) v;
            ss << "--h2-proj " << h2_proj << "\n";
        }
        else if (!strcmp(argv[i], "--gamma-damp")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gamma_damp = atof(argv[++i]);
            ss << "--gamma-damp " << gamma_damp << "\n";
        }
        else if (!strcmp(argv[i], "--gamma-damp-gamw")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gamw_damp = atof(argv[++i]);
            ss << "--gamma-damp-gamw " << gamw_damp << "\n";
        }
        else if (!strcmp(argv[i], "--gam1-init")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gam1_init = atof(argv[++i]);
            ss << "--gam1-init " << gam1_init << "\n";
        }
        else if (!strcmp(argv[i], "--gam1-add-info")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gam1_add_info = atof(argv[++i]);
            ss << "--gam1-add-info " << gam1_add_info << "\n";
        }
        else if (!strcmp(argv[i], "--a-scale")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            a_scale = atof(argv[++i]);
            ss << "--a-scale " << a_scale << "\n";
        }
        else if (!strcmp(argv[i], "--gamw-init")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            gamw_init = atof(argv[++i]);
            ss << "--gamw-init " << gamw_init << "\n";
        }
        else if (!strcmp(argv[i], "--probit-var")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            probit_var = atof(argv[++i]);
            ss << "--probit-var" << probit_var << "\n";
        }
        else if (!strcmp(argv[i], "--h2")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            h2 = atof(argv[++i]);
            ss << "--h2 " << h2 << "\n";
        }
        else if (!strcmp(argv[i], "--EM-max-iter")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --EM-max-iter has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            EM_max_iter = (unsigned int) atoi(argv[++i]);
            ss << "--EM-max-iter " << EM_err_thr << "\n";
        }
        else if (!strcmp(argv[i], "--Mt")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --Mt has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            Mt = (unsigned int) atoi(argv[++i]);
            ss << "--Mt " << Mt << "\n";
        }
        else if (!strcmp(argv[i], "--CV")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --CV has to be a positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            CV = (unsigned int) atoi(argv[++i]);
            ss << "--CV " << CV << "\n";
        }
        else if (!strcmp(argv[i], "--C")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 0) {
                std::cout << "FATAL  : option --C has to be a non-negative integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            C = (unsigned int) atoi(argv[++i]);
            ss << "--C " << C << "\n";
        }
        else if (!strcmp(argv[i], "--N")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --N has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            N = (unsigned int) atoi(argv[++i]);
            ss << "--N " << N << "\n";
        }
        else if (!strcmp(argv[i], "--N-test")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --N_test has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            N_test = (unsigned int) atoi(argv[++i]);
            ss << "--N-test " << N_test << "\n";
        }
        else if (!strcmp(argv[i], "--Mt-test")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --Mt_test has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            Mt_test = (unsigned int) atoi(argv[++i]);
            ss << "--Mt-test " << Mt_test << "\n";
        }
        else if (!strcmp(argv[i], "--CG-max-iter")){ // strcmp return 0 if both strings are identical
            if (i == argc - 1) fail_if_last(argv, i);
            if (atoi(argv[i + 1]) < 1) {
                std::cout << "FATAL  : option --CG-max-iter has to be a strictly positive integer! (" << argv[i + 1] << " was passed)" << std::endl;
                exit(EXIT_FAILURE);
            }
            CG_max_iter = (unsigned int) atoi(argv[++i]);
            ss << "--CG-max-iter " << CG_max_iter << "\n";
        }
        else {
            std::cout << "FATAL: option \"" << argv[i] << "\" unknown\n";
            exit(EXIT_FAILURE);
        }
    }

    if (rank == 0)
        std::cout << ss.str() << std::endl;
}

void Options::list_phen_files() const {
    for (auto phen = phen_files.begin(); phen != phen_files.end(); ++phen) {
        std::cout << " phen file: " << *phen << std::endl;
    } 
}

// Catch missing argument on last passed option
void Options::fail_if_last(char** argv, const int i) {
    std::cout << "FATAL  : missing argument for last option \"" << argv[i] <<"\". Please check your input and relaunch." << std::endl;
    exit(EXIT_FAILURE);
}

// Check for minimal setup: a bed file + a dim file + phen file(s)
void Options::check_options() {
    if (get_bed_file() == "" && get_bed_file_test() == "") {
        std::cout << "FATAL  : no bed file provided! Please use the --bed-file option." << std::endl;
        exit(EXIT_FAILURE);
    }
}
