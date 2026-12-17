import os
import sys
import pysam
import numpy as np
from spectre.analysis.analysis import CNVAnalysis
from spectre.analysis.analysis_cancer import CNVAnalysisCancer
from spectre.analysis.snv_analysis import SNVAnalysis
from spectre.analysis.snv_analysis import LOHAnalysisCancer
from spectre.config import SpectreCallParam
from spectre.util import logger
from spectre.util.term_colors import TermColors


class SpectreCNV:


    def __init__(self,spectre_version ,spectre_args, coverage_filepath, sample_id, mdr_file_path, genome_info, debug_dir="",spectre_command=""):
        self.logger = logger.setup_log(__name__, spectre_args.as_dev)
        self.spectre_version = spectre_version
        self.spectre_command = spectre_command
        # from params
        self.genome_info = genome_info
        # self.metadata_reference = metadata_file_fasta no need to be saved
        self.sample_id = sample_id if sample_id != "" else "sample-"
        self.spectre_args = spectre_args
        # Other needed params
        self.mosdepth_data = None
        # output bed dir/file
        self.out_bed = os.path.join(os.path.join(self.spectre_args.out_dir, f'{self.sample_id}_cnv.bed.gz'))
        # output VCF dir/file
        self.out_vcf = os.path.join(os.path.join(self.spectre_args.out_dir, f'{self.sample_id}_cnv.vcf.gz'))
        # mosdepth coverage file
        self.mosdepth_coverage_file = self.set_coverage_files(coverage_filepath)
        # population
        self.population = {}
        # Analysis params
        if spectre_args.cancer:
            pass
            # TODO: we need to implement the change in thresholds based on tumor purity
        # SNV
        self.snv_analysis = LOHAnalysisCancer if spectre_args.cancer else SNVAnalysis
        self.debug_dir = debug_dir
        # CNV
        self.cnv_analysis = CNVAnalysis(coverage_file=self.mosdepth_coverage_file, outbed=self.out_bed,
                                        outvcf=self.out_vcf, sample_id=self.sample_id,
                                        spectre_args=self.spectre_args, metadata_ref=mdr_file_path,
                                        genome_info=genome_info, debug_dir=debug_dir)
        self.cnv_analysis.spectre_version = self.spectre_version
        self.cnv_analysis.spectre_command = self.spectre_command

    def set_coverage_files(self, coverage_filepath: str):
        self.logger.info(f'Spectre using coverage: {str(coverage_filepath)}')
        if coverage_filepath.endswith(".bed.gz"):
            if not os.path.isfile(f"{coverage_filepath}.csi"):
                try:
                    self.logger.warning(f'Coverage file found but index is missing trying to index {coverage_filepath}')
                    pysam.tabix_index(coverage_filepath, preset="bed", force=True,csi=True)
                except AttributeError:
                    self.logger.error(f"Could not create (.csi) index file for: {coverage_filepath}")
                    self.logger.error(f"Please index the coverage file manually (e.g. Tabix)")
                    sys.exit(1)
            return coverage_filepath
        self.logger.error(f"Coverage file '{coverage_filepath}' is not form the correct format")
        sys.exit(1)

    """
    MAIN analysis pipeline incluide CNV and SNV analysis (CN neutral and LoH)
    1.  if cancer mode is used, it needs to provide coverage and SNV data of the control sample in the cancer option
            separated with a comma (i.e coverage.bed.gz,snv.vcf.gz) and the specialized cancer pipelines will be used
        otherwise use regular pipeline
    2.  if SNV data is provided, use it to compute the coverage statistics based on 'perfect-het sites', 
            i.e GT=0/1 VAF/AF=0.5+-e where e is a small number
        if SNV data is not provided, use genome-wide coverage to compute the coverage statistics
    3.  perform CNV calling
    4.  perform LOH calling
    5.  output results
    """
    def cnv_call(self):
        if self.spectre_args.is_cancer:
            self.logger.info(f"{TermColors.bold}Cancer mode{TermColors.reset}, SNV and coverage data for tumor and " +
                             f"control samples is mandatory. CN neutral will be estimated using het SNVs")
            # expecting 2 files in cancer parameter
            if len(self.spectre_args.cancer.split(",")) != 2:
                self.logger.error(f"Two files (comma-separated) are expected i.e. snv.vcf.gz,coverage.bed.gz. "
                                  f"Exiting with error")
                sys.exit(1)
            # SNV mandatory in cancer
            if "" == self.spectre_args.snv:
                self.logger.error(f"Tumor SNV data is mandatory, none provided. Exiting with error")
                sys.exit(1)
        if self.spectre_args.snv != "":
            # Use SNV for parameter estimation
            self.logger.info("CNVCaller COVERAGE + SNV: Analysing CN neutral state from SNV data")
            self.snv_analysis = LOHAnalysisCancer(args=self.spectre_args, genome=self.genome_info,snv_only=self.spectre_args.is_cancer)
            self.snv_analysis.snv_copy_number_state()
            self.cnv_analysis.snv_derived_cn_neutral.set_values(median=self.snv_analysis.cn_neutral_coverage_med,
                                                                average=self.snv_analysis.cn_neutral_coverage_mean,
                                                                stdev=self.snv_analysis.cn_neutral_coverage_stdev,
                                                                q025=self.snv_analysis.cn_neutral_coverage_quantile025,
                                                                q05=self.snv_analysis.cn_neutral_coverage_quantile05,
                                                                q10=self.snv_analysis.cn_neutral_coverage_quantile10,
                                                                q90=self.snv_analysis.cn_neutral_coverage_quantile90,
                                                                q15=self.snv_analysis.cn_neutral_coverage_quantile15,
                                                                q85=self.snv_analysis.cn_neutral_coverage_quantile85,
                                                                q25=self.snv_analysis.cn_neutral_coverage_quantile25,
                                                                q75=self.snv_analysis.cn_neutral_coverage_quantile75,
                                                                q95=self.snv_analysis.cn_neutral_coverage_quantile95,
                                                                q975=self.snv_analysis.cn_neutral_coverage_quantile975,
                                                                minv=np.nanmin(self.snv_analysis.perfect_het_depth),
                                                                maxv=np.nanmax(self.snv_analysis.perfect_het_depth),
                                                                ploidy=self.spectre_args.ploidy
                                                                )

        # Data normalization - As to be done in either way COVERAGE or LOH mode.
        # If its in LOH mode --> Use predetermined normalization value
        self.logger.info("Data normalization and outlier removal (right tail)")
        self.cnv_analysis.data_normalization()
        # continue analysis
        if not self.spectre_args.loh_only:
            # Coverage analysis
            self.logger.info(f"CNV calling - Coverage for sample: {self.sample_id}")
            # get raw CNV for original sample
            self.cnv_analysis.call_cnv_coverage()
            # CNV metrics
            self.cnv_analysis.cnv_metrics.evaluate_cnvs()
            # refine cnvs
            self.cnv_analysis.refine_cnv_calls()
            # CNV metrics
            self.logger.info("Calculate CNV metrics")
            self.cnv_analysis.cnv_metrics.evaluate_cnvs(refined_cnvs=True)

        # SNV analysis
        # Todo: Temporary disabled.
        #if self.spectre_args.snv != "":
        #    self.logger.info("CNV candidates by SNV")
        #    snv_file_basename_no_dot = "_".join(os.path.basename(self.spectre_args.snv).split('.'))
        #    self.snv_analysis.snv_af_bed = f'{self.spectre_args.out_dir}/tmp/{snv_file_basename_no_dot}.bed'
        #    # Compare candidates to AF/SNV
        #    self.snv_analysis.call_cnv_af_region(self.cnv_analysis.cnv_calls_list)
        #    self.cnv_analysis.cnv_calls_list_af_filtered = self.snv_analysis.cnv_calls_list_af
        #    # LoH
        #    self.logger.info(f"{TermColors.bold}{TermColors.Fg.cyan}Starting LOH{TermColors.reset}")
        #    if self.spectre_args.cancer:
        #        self.snv_analysis.loh_purity(existing_cnv_ids=self.cnv_analysis.existing_cnv_ids)
        #    else:
        #        self.snv_analysis.loh(existing_cnv_ids=self.cnv_analysis.existing_cnv_ids)
        #    self.logger.info(f"{TermColors.bold}Saving final LOH calls{TermColors.reset}")
        #    self.cnv_analysis.snv_loh, self.cnv_analysis.snv_loh_raw = self.snv_analysis.loh_pass_and_non_pass()
        # Not yet
        # Check for breakpoints
        if self.spectre_args.snfj != "":
            self.logger.info("Checking breakpoints from the SNFJ file")
            self.cnv_analysis.check_snfj_breakpoints(self.spectre_args.snfj)
        # Make output files
        self.logger.info("Merge CNV and LoH candidates")
        self.cnv_analysis.cnv_loh_candidate_merge()
        # SNFJ_only is true -> filter out all candidates with flag true
        if self.spectre_args.snfj_only:
            self.logger.info("SNFJ only mode, filtering out all candidates with flag true")
            self.cnv_analysis.filter_candidates_by_snfj_flag()
        self.logger.info("Final candidates are written to .spc file")
        self.cnv_analysis.write_intermediate_candidates()
        self.logger.info("Results are writen to bed file")
        self.cnv_analysis.cnv_result_bed()
        self.logger.info("Results are writen to VCF file")
        self.cnv_analysis.cnv_result_vcf()
        self.logger.info("Result plot in progress")
        self.cnv_analysis.cnv_plot()
        # End
        self.logger.info(f"Output dir: {TermColors.bold}{self.spectre_args.out_dir}{TermColors.reset}")
        self.logger.info(f"{TermColors.bold}{TermColors.Fg.cyan}Done with sample {self.sample_id}{TermColors.reset}")
