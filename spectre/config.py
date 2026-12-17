class SpectreCallParam(object):
    def __init__(self):
        self.bin_size = 1  # in kb
        self.coverage_dir: list = []
        self.sample_id: list = []
        self.out_dir = ""
        self.reference = ""
        self.metadata_filename = ""
        self.snv = ""
        self.no_snv_file = False
        self.n_size = 5
        self.save_only = False  # this one is not updated as we need the return to occur
        self.black_list = ""
        self.only_chr_list: list
        self.ploidy = 2
        self.ploidy_chr_list = ""
        self.min_chr_len = 1000000
        self.min_cnv_len_overwrite = 100000
        self.min_cnv_len = 1000000
        self.sample_coverage_overwrite = None
        self.call_from_console = False
        self.cancer = ""
        self.is_cancer = False
        self.cancer_coverage_file = ""
        self.cancer_snv_file = ""
        self.tumor_purity = 1.0
        # dev/debug + hidden params
        self.as_dev = False
        self.max_std_outlier_rm = 5
        self.mosdepth_cov_genome_chr_diff = 0.10  # 10%
        self.lower_2n_threshold = 1.5
        self.upper_2n_threshold = 2.5
        self.cov_diff_threshold = 0.80
        self.dist_proportion = 0.25
        self.candidate_final_threshold = 10000  # 10kb
        self.loh_only = False
        self.loh_min_snv_perkb = 10
        self.loh_min_snv_total = 100
        self.loh_min_region_size = 1000000
        self.cn_neutral_arg = 0.0
        self.population_mosdepth = []
        self.threads = 1
        self.run_population_mode = False
        #self.disable_max_coverage = False
        self.debug_dir = ""
        self.tmp_dir = ""
        self.img_dir = ""

    def __repr__(self) -> str:
        return f'SpectreCallParam(\n' + \
            f'    bin_size = {self.bin_size} \n' + \
            f'    coverage_dir = {",".join(self.coverage_dir)} \n' + \
            f'    sample_id = {",".join(self.sample_id)} \n' + \
            f'    out_dir = {self.out_dir} \n' + \
            f'    reference = {self.reference} \n' + \
            f'    metadata_filename = {self.metadata_filename} \n' + \
            f'    snv = {self.snv} \n' + \
            f'    snv = {self.no_snv_file} \n' + \
            f'    n_size = {self.n_size} \n' + \
            f'    save_only = {self.save_only} \n' + \
            f'    black_list = {self.black_list} \n' + \
            f'    only_chr_list = {self.only_chr_list} \n' + \
            f'    ploidy = {self.ploidy} \n' + \
            f'    ploidy_chr_list = {self.ploidy_chr_list} \n' + \
            f'    min_cnv_len = {self.min_cnv_len} \n' + \
            f'    sample_coverage_overwrite = {self.sample_coverage_overwrite} \n' + \
            f'    call_from_console = {self.call_from_console} \n' + \
            f'    cancer = {self.cancer} \n' + \
            f'    is_cancer = {self.is_cancer} \n' + \
            f'    tumor_purity = {self.tumor_purity} \n' + \
            f'    as_dev = {self.as_dev} \n' + \
            f'    max_std_outlier_rm = {self.max_std_outlier_rm} \n' + \
            f'    mosdepth_cov_genome_chr_diff = {self.mosdepth_cov_genome_chr_diff} \n' + \
            f'    lower_2n_threshold = {self.lower_2n_threshold} \n' + \
            f'    upper_2n_threshold = {self.upper_2n_threshold} \n' + \
            f'    cov_diff_threshold = {self.cov_diff_threshold} \n' + \
            f'    dist_proportion = {self.dist_proportion} \n' + \
            f'    candidate_final_threshold = {self.candidate_final_threshold} \n' + \
            f'    loh_min_snv_perkb = {self.loh_min_snv_perkb} \n' + \
            f'    loh_min_snv_total = {self.loh_min_snv_total} \n' + \
            f'    loh_min_region_size = {self.loh_min_region_size} \n' + \
            f'    cn_neutral_arg = {self.cn_neutral_arg} \n' + \
            f'    population_mosdepth = {self.population_mosdepth} \n' + \
            f'    threads = {self.threads} \n' + \
            f'    run_population_mode = {self.run_population_mode} \n' + \
            f')'

    def set_params_from_args(self, user_args):
        # self.bin_size = user_args.bin_size
        self.coverage_dir = user_args.coverage_dir
        self.sample_id = user_args.sample_id
        self.out_dir = user_args.output_dir
        self.reference = user_args.reference
        self.metadata_filename = user_args.metadata_filename
        self.snv = user_args.snv_file
        self.no_snv_file = user_args.no_snv_file
        self.snfj = user_args.snfj_file
        self.snfj_only = user_args.snfj_only
        self.black_list = user_args.black_list_file
        self.only_chr_list = user_args.only_chr_list.split(",") if user_args.only_chr_list != "" else []
        self.ploidy = user_args.ploidy
        self.ploidy_chr_list = user_args.ploidy_chr
        self.min_cnv_len = user_args.min_cnv_len
        self.min_chr_len = user_args.min_chr_len
        self.sample_coverage_overwrite = user_args.sample_coverage_overwrite
        self.n_size = user_args.n_size
        self.threads = user_args.threads
        self.run_population_mode = user_args.run_population_mode
        #self.disable_max_coverage = user_args.disable_max_coverage
        #self.loh_min_snv_perkb = user_args.loh_min_snv_perkb
        #self.loh_min_snv_total = user_args.loh_min_snv_total
        #self.loh_min_region_size = user_args.loh_min_region_size
        #self.cancer = user_args.cancer
        #self.is_cancer = True if self.cancer != "" else False
        #self.cancer_coverage_file = user_args.cancer_coverage_file
        #self.cancer_snv_file = user_args.cancer_snv_file
        #self.loh_only = user_args.loh_only
        #self.tumor_purity = user_args.tumor_purity
        self.cn_neutral_arg = user_args.cn_neutral
        # dev/debug + hidden params
        self.as_dev = user_args.as_dev
        self.dev_max_std_outlier_rm = user_args.max_std_outlier_rm  # 5
        self.dev_mosdepth_cov_genome_chr_diff = user_args.mosdepth_cov_genome_chr_diff  # 0.10  # 10%
        self.dev_lower_2n_threshold = user_args.lower_2n_threshold  # 1.5
        self.dev_upper_2n_threshold = user_args.upper_2n_threshold  # 2.5
        self.dev_cov_diff_threshold = user_args.cov_diff_threshold  # 0.80
        self.dev_dist_proportion = user_args.dist_proportion  # 0.25
        # self.dev_candidate_final_threshold = user_args.candidate_final_threshold  # 100000  # 100kb


class SpectreMetadataParam(object):
    def __init__(self):
        self.reference = ""
        self.bin_size = 1
        self.metadata_filename = ""
        self.out_dir = ""
        self.n_size = 5
        self.save_only = False
        self.as_dev = False
        self.black_list = ""
        self.call_from_console = False

    def set_params_from_args(self, user_args, metadata_from_console=False):
        self.reference = user_args.reference
        self.metadata_filename = user_args.metadata_filename
        self.out_dir = user_args.output_dir
        self.n_size = user_args.n_size
        self.save_only = user_args.save_only
        self.as_dev = user_args.as_dev
        self.call_from_console = metadata_from_console

    def set_params_from_spectre(self, user_spectre_args):
        self.reference = user_spectre_args.reference
        # self.bin_size = user_spectre_args.bin_size
        self.metadata_filename = user_spectre_args.metadata_filename
        self.out_dir = user_spectre_args.out_dir
        self.n_size = user_spectre_args.n_size
        self.save_only = user_spectre_args.save_only
        self.black_list = user_spectre_args.black_list
        self.as_dev = user_spectre_args.as_dev


class SpectrePopulationMode(object):
    def __init__(self):
        self.candidates = []
        self.sample_id = ""
        self.out_dir = ""
        self.reference = ""
        self.reciprocal_overlap= 0.8
        self.as_dev = False
        self.disable_quality_filter = False
        self.snfj_only = False

    def set_params_from_args(self, user_args):
        self.candidates = user_args.population_candidates
        self.sample_id = user_args.sample_id
        self.out_dir = user_args.output_dir
        self.reference = user_args.reference
        self.reciprocal_overlap = user_args.reciprocal_overlap
        self.as_dev = user_args.as_dev
        self.disable_quality_filter = user_args.disable_quality_filter
        self.snfj_only = user_args.snfj_only
