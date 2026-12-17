import collections
import os
import sys
import gzip
import math
import copy
import pysam
import numpy as np
import subprocess

from spectre.config import SpectreCallParam
from collections import defaultdict
from spectre.util import logger
from spectre.util.term_colors import TermColors
from spectre.classes.loh_candidate import LoHCandidate
from spectre.libs.unidip.unidip import UniDip
from spectre.util.vcf_parser import VCFParser
from spectre.util.cnv_id import CNV_ID
from spectre.analysis.call_cnv_AF import CNVCall as CNVAnalysisSNP
from spectre.util.timing_dev import DevTiming


# testing need to be DELETED
# loh_stats_file = './spectre-cnv/data/loh_stats_1000g_v1.json'
# json_file = open(loh_stats_file)
# loh_stats = json.load(json_file)


class SNVAnalysis(object):
    def __init__(self, genome: dict, args: SpectreCallParam):
        # logger
        self.logger = logger.setup_log(__name__, args.as_dev)
        self.spectre_args = args
        # params
        self.genome_info = genome
        # self.coverage = coverage
        self.snv_file = args.snv
        self.sample_id = args.sample_id[0]
        # snv
        self.gt_tag = "GT"
        self.dp_tag = "DP"
        if self.snv_file != "":
            self.file_check()
            self.snv_vcf = pysam.VariantFile(self.snv_file)
            ad = "AD"  # AD = Read depth for each allele --> Clair3 and DeepVariant use AD
            header = self.snv_vcf.header.formats.keys()
            self.header_has_tags = self.gt_tag in header and self.dp_tag in header and ad in header
            if not self.header_has_tags:
                self.logger.error("Not all tags needed are present in the SNV VCF file. Please remove the SNV file")
                sys.exit(1)
            self.ad_tag = ad
        else:
            self.snv_vcf: pysam.VariantFile
            self.header_has_tags: bool
            self.ad_tag: str
        # AF for CNVs
        self.snv_af_bed: str
        self.cnv_calls_list_af: dict
        # arguments for loh
        if args is not None:
            self.loh_min_snv_perkb = args.loh_min_snv_perkb
            self.loh_min_snv_total = args.loh_min_snv_total
            self.loh_min_region_size = args.loh_min_region_size
            self.ploidy = args.ploidy
        else:
            # Default in case not provided
            self.loh_min_snv_perkb = 3
            self.loh_min_snv_total = 100
            self.loh_min_region_size = 100000.0
        # min values in case someone is funny
        if self.loh_min_snv_perkb < 0.1:
            self.logger.warning(f'Min acceptable value for "--loh-min-snv-perkb" is 0.1')
            self.loh_min_snv_perkb = 0.1
        if self.loh_min_snv_total < 10:
            self.logger.warning(f'Min acceptable value for "--loh-min-snv-total" is 10')
            self.loh_min_snv_total = 10
        if self.loh_min_region_size < 10000.0:
            self.logger.warning(f'Min acceptable value for "--loh-min-region-size" is 10000')
            self.loh_min_region_size = 10000.0
        # CN 2x
        self.perfect_het_depth = []
        self.cn_neutral_coverage_med = np.nan
        self.cn_neutral_coverage_mean = np.nan
        self.cn_neutral_coverage_stdev = np.nan
        self.cn_neutral_coverage_quantile025 = np.nan
        self.cn_neutral_coverage_quantile05 = np.nan
        self.cn_neutral_coverage_quantile10 = np.nan
        self.cn_neutral_coverage_quantile90 = np.nan
        self.cn_neutral_coverage_quantile15 = np.nan
        self.cn_neutral_coverage_quantile85 = np.nan
        self.cn_neutral_coverage_quantile25 = np.nan
        self.cn_neutral_coverage_quantile75 = np.nan
        self.cn_neutral_coverage_quantile95 = np.nan
        self.cn_neutral_coverage_quantile975 = np.nan
        # currently fixed
        self.max_abs_dev_2x = 0.2
        self.gt_het = (0, 1)
        self.gt_ref = (0, 0)
        self.gt_alt = (1, 1)
        self.gt_use = [self.gt_ref, self.gt_het, self.gt_alt]
        # snv qual
        self.max_deviation_perfect_het_af = 0.12
        self.perfect_het_af = 0.5
        self.min_snv_qual = 10
        self.min_coverage_site = 3
        self.min_hom_alt_af = 0.75
        self.min_het_chr_sites = 0.4  # 40%
        self.min_gt_alt_prop = 0.85  # 85%
        #
        # LoH candidates
        self.loh_candidate_dict = {}
        self.loh_candidate_list = []
        self.merged_loh_candidate_list = []
        # Source for LoH size https://elifesciences.org/articles/70339
        # TODO: add mode for bed file in genes
        self.min_chr_length = 1e6

    def __repr__(self):
        return f"""
        # Basic
        args: {self.spectre_args}
        genome: {self.genome_info}
        SNV: {self.snv_file}
        Sample ID: {self.sample_id}
        SNV VCF: {self.snv_vcf}
        TAGS: {self.gt_tag}, {self.dp_tag}
        # LoH and candidates
        Candidate dict: {self.loh_candidate_dict}
        Candidate list: {self.loh_candidate_list}
        Merged candidates: {self.merged_loh_candidate_list}
        # LoH Qual
        SNV/Kb: {self.loh_min_snv_perkb}
        SNV total: {self.loh_min_snv_total}
        LoH min size: {self.loh_min_region_size}
        Perfect het cover: {self.perfect_het_depth}
        # Stats CNV
        Coverage median: {self.cn_neutral_coverage_med}
        Coverage mean: {self.cn_neutral_coverage_mean}
        Coverage stdev: {self.cn_neutral_coverage_stdev}
        Coverage q10: {self.cn_neutral_coverage_quantile10}
        Coverage q90: {self.cn_neutral_coverage_quantile90}
        # Genotypes: {self.gt_het}, {self.gt_ref}, {self.gt_alt} | {self.gt_use}
        max_abs_dev_2x: {self.max_abs_dev_2x}
        # SNV Qual
        Deviation from perfect het: {self.max_deviation_perfect_het_af}
        Perfect het VAF/AF: {self.perfect_het_af}
        SNV min QUAL: {self.min_snv_qual}
        Min coverage site: {self.min_coverage_site}
        Min VAF ALTs (Def): {self.min_hom_alt_af}
        Min Het sites: {self.min_het_chr_sites}
        Min GT ALT proportion: {self.min_gt_alt_prop}
        # Misc
        Ploidy: {self.ploidy}
        Min Contig size: {self.min_chr_length}
        # TO be removed:
        snv_af_bed: {self.snv_af_bed}
        cnv_calls_list_af: {self.cnv_calls_list_af}
    """

    def file_check(self):
        vcffile = VCFParser(as_dev=self.spectre_args.as_dev)
        new_snv_file = vcffile.vcf_has_index(self.snv_file)
        self.snv_file = new_snv_file
        # check if VCF file contigs are in genome_info
        vcf_contigs = []
        with pysam.VariantFile(self.snv_file) as vcf:
            vcf_contigs = list(vcf.header.contigs)
        # check all self.genome_info["chromosomes"] are in vcf_contigs
        for chrom in self.genome_info["chromosomes"]:
            if chrom not in vcf_contigs:
                self.logger.info(f"Reference chromosome names:  {', '.join(self.genome_info['chromosomes'])}")
                self.logger.info(f"SNV VCF chromosome names:    {', '.join(vcf_contigs)}")
                self.logger.error(f"VCF chromosome names do not match the reference chromosome names!")
                self.logger.error(f"Check if the VCF file is using the same reference genome as the one provided to Spectre")
                sys.exit(1)

    def snv_multimodal_detect(self):
        self.het_dump()
        self.logger.debug(f"perfect_hed_depth: mean={round(np.nanmean(self.perfect_het_depth),3)}, median={round(np.nanmedian(self.perfect_het_depth),3)}")
        self.het_clean() if len(self.perfect_het_depth) > 0 and np.max(self.perfect_het_depth) > 10 * np.nanmean(self.perfect_het_depth) else None
        #self.het_clean() if np.max(self.perfect_het_depth) > 10 * np.nanmean(self.perfect_het_depth) else None
        detect_miltimodal = UniDip(self.perfect_het_depth,is_hist=True)
        dist_detected = detect_miltimodal.run()
        # if more than 1 then multimodal detected, we expect the first peak is 2x
        if len(dist_detected) > 1:
            self.logger.info(f'Multimodal distributions found ({len(dist_detected)}) => {dist_detected}')
            # we expect that the first one is 2x, then 4x and so on
            dist_se = dist_detected[0]
            start, end = dist_se
            self.cn_neutral_coverage_med = np.nanmedian(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_mean = np.nanmean(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_stdev = np.nanstd(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_quantile025 = np.nanquantile(self.perfect_het_depth[start:end], 0.025)
            self.cn_neutral_coverage_quantile05 = np.nanquantile(self.perfect_het_depth[start:end], 0.05)
            self.cn_neutral_coverage_quantile10 = np.nanquantile(self.perfect_het_depth[start:end], 0.10)
            self.cn_neutral_coverage_quantile90 = np.nanquantile(self.perfect_het_depth[start:end], 0.90)
            self.cn_neutral_coverage_quantile15 = np.nanquantile(self.perfect_het_depth[start:end], 0.15)
            self.cn_neutral_coverage_quantile85 = np.nanquantile(self.perfect_het_depth[start:end], 0.85)
            self.cn_neutral_coverage_quantile25 = np.nanquantile(self.perfect_het_depth[start:end], 0.25)
            self.cn_neutral_coverage_quantile75 = np.nanquantile(self.perfect_het_depth[start:end], 0.75)
            self.cn_neutral_coverage_quantile95 = np.nanquantile(self.perfect_het_depth[start:end], 0.95)
            self.cn_neutral_coverage_quantile975 = np.nanquantile(self.perfect_het_depth[start:end], 0.975)
        elif 1 == len(dist_detected):
            self.logger.info(f'No multimodal distributions found ({len(dist_detected)}) => {dist_detected}')
            [dist_se] = dist_detected
            start, end = dist_se
            self.cn_neutral_coverage_med = np.nanmedian(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_mean = np.nanmean(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_stdev = np.nanstd(self.perfect_het_depth[start:end])
            self.cn_neutral_coverage_quantile025 = np.nanquantile(self.perfect_het_depth[start:end], 0.025)
            self.cn_neutral_coverage_quantile05 = np.nanquantile(self.perfect_het_depth[start:end], 0.05)
            self.cn_neutral_coverage_quantile10 = np.nanquantile(self.perfect_het_depth[start:end], 0.10)
            self.cn_neutral_coverage_quantile90 = np.nanquantile(self.perfect_het_depth[start:end], 0.90)
            self.cn_neutral_coverage_quantile15 = np.nanquantile(self.perfect_het_depth[start:end], 0.15)
            self.cn_neutral_coverage_quantile85 = np.nanquantile(self.perfect_het_depth[start:end], 0.85)
            self.cn_neutral_coverage_quantile25 = np.nanquantile(self.perfect_het_depth[start:end], 0.25)
            self.cn_neutral_coverage_quantile75 = np.nanquantile(self.perfect_het_depth[start:end], 0.75)
            self.cn_neutral_coverage_quantile95 = np.nanquantile(self.perfect_het_depth[start:end], 0.95)
            self.cn_neutral_coverage_quantile975 = np.nanquantile(self.perfect_het_depth[start:end], 0.975)
        else:
            # something happened / possible error, use all
            self.cn_neutral_coverage_med = np.nanmedian(self.perfect_het_depth)
            self.cn_neutral_coverage_mean = np.nanmean(self.perfect_het_depth)
            self.cn_neutral_coverage_stdev = np.nanstd(self.perfect_het_depth)
            self.cn_neutral_coverage_quantile025 = np.nanquantile(self.perfect_het_depth, 0.025)
            self.cn_neutral_coverage_quantile05 = np.nanquantile(self.perfect_het_depth, 0.05)
            self.cn_neutral_coverage_quantile10 = np.nanquantile(self.perfect_het_depth, 0.10)
            self.cn_neutral_coverage_quantile90 = np.nanquantile(self.perfect_het_depth, 0.90)
            self.cn_neutral_coverage_quantile15 = np.nanquantile(self.perfect_het_depth, 0.15)
            self.cn_neutral_coverage_quantile85 = np.nanquantile(self.perfect_het_depth, 0.85)
            self.cn_neutral_coverage_quantile25 = np.nanquantile(self.perfect_het_depth, 0.25)
            self.cn_neutral_coverage_quantile75 = np.nanquantile(self.perfect_het_depth, 0.75)
            self.cn_neutral_coverage_quantile95 = np.nanquantile(self.perfect_het_depth, 0.95)
            self.cn_neutral_coverage_quantile975 = np.nanquantile(self.perfect_het_depth, 0.975)

    def het_dump(self):
        if self.spectre_args.as_dev:
            self.logger.debug(os.path.exists(self.spectre_args.debug_dir))
            het_dump_file = gzip.open(f'{self.spectre_args.debug_dir}/het_dump.txt.gz', 'wt')
            for het in self.perfect_het_depth:
                het_dump_file.write(f'{het}\n')
            het_dump_file.close()

    def het_clean(self):
        # remove top 2% coverage
        p98 = np.percentile(np.array(self.perfect_het_depth), 98)
        self.logger.debug(f'p98 HET filter = {p98}')
        tmp = np.array(copy.deepcopy(self.perfect_het_depth))
        self.perfect_het_depth = np.sort(tmp[tmp<=p98])
        #for het in tmp:
        #    if het <= p98:
        #        self.perfect_het_depth.append(het)
        self.logger.debug(f'HET: {len(tmp)} |  p98 HET {len(self.perfect_het_depth)}')

    def _is_gt_het(self, snv):
        return snv[self.gt_tag] == self.gt_het

    def snv_nhet_chromosome(self):
        self.logger.debug(f'Het sites count per chromosome')
        chr_het = defaultdict(int)
        chr_alt = defaultdict(int)
        chr_all = defaultdict(int)
        cov_het = defaultdict(int)
        # go to begginging of file
        self.snv_vcf.seek(0)
        for snv_record in self.snv_vcf.fetch():
            try:
                [snv] = snv_record.samples.values()
            except ValueError:
                [snv] = snv_record.samples.values()[0]
            chr_all[snv_record.chrom] += 1
            # check for multiple AFs in snv
            if type(snv[self.ad_tag]) == tuple:
                continue
            if "PASS" not in snv_record.filter:
                continue
            if snv_record.qual > self.min_snv_qual and snv[self.dp_tag] > self.min_coverage_site:
                # We only expect a single sample column in the VCF
                # get only HET genotypes
                if self._is_gt_het(snv):
                    if abs(self.perfect_het_af - snv[self.ad_tag]) < self.max_deviation_perfect_het_af:
                        chr_het[snv_record.chrom] += 1
                        cov_het[snv_record.chrom] += snv[self.dp_tag]
                else:
                    if snv[self.ad_tag] >= self.min_hom_alt_af:
                        chr_alt[snv_record.chrom] += 1
        for chro in self.genome_info["chromosomes"]:
            chr_het_cov = cov_het[chro] / chr_het[chro] if chr_het[chro] > 0 else 0
            all_used = float(chr_alt[chro] + chr_het[chro])
            self.logger.debug(f'{chro}\t{chr_all[chro]}\t{chr_het[chro]}\t{chr_alt[chro]}\t{round(chr_het_cov, 2)}x\t' \
                              f'{round(chr_het[chro] / all_used * 100, 2)}% het pass | ' \
                              f'{round(chr_het[chro] / chr_all[chro] * 100, 2)}% het all') if all_used > 0 else None
        self.logger.debug(f'Use chromsomes based on proportion of het sites')
        use_this_chr_for_norm = []
        for chro in self.genome_info["chromosomes"]:
            all_used = float(chr_alt[chro] + chr_het[chro])
            if all_used > 0:
                chr_het_cov = cov_het[chro] / chr_het[chro]
                if chr_het[chro] / all_used > self.min_het_chr_sites:
                    use_this_chr_for_norm.append(chro)
        self.logger.debug(use_this_chr_for_norm)
        return use_this_chr_for_norm

    def get_snps_afs_at_cnv_region(self, cnv) -> list:
        """
        Retrieves allele frequencies (AF) from SNPs within a specified CNV region.
        :param cnv: CNV object containing the region of interest.
        :return: A list of minor allele frequencies (mAFs) for SNPs within the CNV region.
        """
        result_AFs = []

        # Calculating a dynamic region offset based on the size of the CNV. Idea is to have a start offset of 10kb which
        # increases to its max at around 60kb. This is done by using a s curve function (sigmoid)
        if cnv.size < 50000:
            #cnv_offset = abs(int((10000/(1+5000*np.exp(-0.0002*cnv.size)))+5000)) old
            cnv_offset = abs(int((7500/(1+2500*np.exp(-0.00025*cnv.size)))+2500))
        else:
            cnv_offset = 10000

        filtered_start = int(cnv.start)+cnv_offset
        filtered_end = min(int(cnv.end)-cnv_offset, int(self.genome_info["chr_lengths"][cnv.chromosome]))

        if filtered_end < filtered_start:
            self.logger.debug(f"CNV {cnv.chromosome}:{cnv.start}-{cnv.end} with offset: {cnv_offset} is too small! Falling back to no offset")
            filtered_end = int(cnv.end)
            filtered_start = int(cnv.start)

        cnv_region = f'{cnv.chromosome}:{filtered_start}-{filtered_end}'
        cnv.snv_lookup_region = (cnv.chromosome, filtered_start, filtered_end)
        #cnv_region = f'{cnv.chromosome}:{cnv.start+5000}-{cnv.end-5000}'
        # Go to the beginning of the VCF file
        self.snv_vcf.seek(0)
        for snv_record in self.snv_vcf.fetch(region=cnv_region):
            try:
                [snv] = snv_record.samples.values()
            except ValueError:
                [snv] = snv_record.samples.values()[0]
            if "PASS" not in snv_record.filter:
                continue
            # Check if SNP record is only a single substitution
            if len(snv_record.ref) != 1 or len(snv_record.alts) != 1:
                continue

            # Check for multiple AFs in snv
            #if type(snv[self.ad_tag]) == tuple:
            #    tmp  = snv[self.ad_tag]
            #    continue
            # Only high quality calls, threshold suggested by Medhat
            if snv_record.qual > self.min_snv_qual and snv[self.dp_tag] >= self.min_coverage_site:
            #if snv_record.qual > 0 and snv[self.dp_tag] >= self.min_coverage_site:
                # Get only ALT genotypes
                #if snv[self.gt_tag] == self.gt_alt:
                #if snv[self.gt_tag] == self.gt_het:
                #maf = snv[self.ad_tag] #if snv[self.ad_tag] < 0.5 else 1 - snv[self.ad_tag]
                #result_mAFs.append(maf)

                # Get allele frequency (AF) from the AD tag using the ref and alt counts
                if type(snv[self.ad_tag]) == tuple:
                    ref, alt = snv[self.ad_tag]
                    af = int(alt) / (int(ref) + int(alt))
                    result_AFs.append(af)

        return result_AFs

    def snv_copy_number_state(self, ploidy=2, return_result=False):
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process="SNV Copy number state compute", name=__name__,
                               debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        self.ploidy = ploidy
        # dev only
        use_chr_het_sites = self.snv_nhet_chromosome()  # self.genome_info["chromosomes"]
        # Params and filters
        # we need a list of the "perfect heterozygous" meaning those with SF close to 50% AF
        # how close, +- 5%
        if len(self.perfect_het_depth) != 0:
            self.perfect_het_depth = []
        # go to begginging of file
        self.snv_vcf.seek(0)
        for snv_record in self.snv_vcf.fetch():
            # We only expect a single sample column in the VCF
            try:
                [snv] = snv_record.samples.values()
            except ValueError:
                [snv] = snv_record.samples.values()[0]
            # check for multiple AFs in snv
            x = type(snv[self.ad_tag])
            if type(snv[self.ad_tag]) != tuple:
                continue
            if "PASS" not in snv_record.filter:
                continue
            if use_chr_het_sites is not None:
                if snv_record.chrom in use_chr_het_sites:
                    # Only high quality calls, threshold suggested by Medhat
                    if snv_record.qual > self.min_snv_qual:
                        # get only HET genotypes
                        if self._is_gt_het(snv):
                            ref, alt = snv[self.ad_tag]
                            af = int(alt) / (int(ref) + int(alt))
                            if abs(self.perfect_het_af - af) < self.max_deviation_perfect_het_af:
                                self.perfect_het_depth.append(snv[self.dp_tag])
            else:
                self.logger.error(f'use_chr_het_sites = {use_chr_het_sites}')
        self.logger.debug(f'n het sites used for normalization = {len(self.perfect_het_depth)}')
        if len(self.perfect_het_depth) < 1:
            self.logger.error(f'No heterozygous sites found in SNV VCF file. Please check the SNV VCF file and try again')
            sys.exit(1)
        # detect multi-modal dist
        self.snv_multimodal_detect()
        # Dev timing ---------- #
        dev_timing.end()
        # -------------------- #
        self.logger.info(f'Copy number neutral at ploidy {TermColors.bold}{self.ploidy} ' +
                         f'is = {TermColors.Fg.blue}{self.cn_neutral_coverage_med}x{TermColors.reset}')
        if return_result:
            return self.cn_neutral_coverage_med

    def call_cnv_af_region(self, cnv_calls_list):
        cnv_by_af = CNVAnalysisSNP(genome_info=self.genome_info,
                                   user_args=self.spectre_args)
        self.logger.info("Calculating CNV events based on SNV data")
        self.cnv_calls_list_af = cnv_by_af.af_cnv_call_region(cnv_calls_list, self.snv_file, self.ad_tag)

    @staticmethod
    def get_score_sigmoid(lohc):
        # https://en.wikipedia.org/wiki/Logistic_function
        # x is the length of the give loh region
        x = lohc.size
        max_score = 60
        midpoint = 1e6  # 1mb has score of 30
        return min(max_score, max_score / (1 + math.exp(-1 * (x / midpoint - 1)))) * np.nanmean(lohc.aflist)

    # LoH
    def candidate_loh(self, existing_cnv_ids):
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process="Candidate LoH selection", name=__name__, debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        loh_save_candidates = False
        # go to start of VCF
        self.snv_vcf.reset()
        # working variables
        max_skip = 2
        min_save = 10
        fails = {"qc": 0, "gt": 0}
        for contigs in self.snv_vcf.header.contigs.items():
            chro, chro_info = contigs
            if chro_info.length > self.min_chr_length and chro in self.spectre_args.only_chr_list:
                # init dict
                if chro not in self.loh_candidate_dict:
                    self.loh_candidate_dict[chro] = []
                # candidate start
                loh_candidates = LoHCandidate()
                total_sites = 0
                min_alt_sites_cand = 0.70
                not_loh_sites, loh_sites_count = 0, 0
                loh_per_cand, sites_per_cand = 0, 0
                # timitng per chr
                dev_timing_chr = DevTiming(timing_process=f' {chro}', name=__name__, debug=self.spectre_args.as_dev)
                dev_timing_chr.start()
                for snv_record in self.snv_vcf.fetch(region=chro):
                    if snv_record.qual > self.min_snv_qual:
                        total_sites += 1
                        [snv] = snv_record.samples.values()
                        if type(snv[self.ad_tag]) == tuple:
                            continue
                        dp, gt, af = int(snv[self.dp_tag]), snv[self.gt_tag], float(snv[self.ad_tag])
                        if gt == self.gt_alt:
                            loh_sites_count += 1
                            loh_per_cand += 1
                            sites_per_cand += 1
                            if not loh_candidates.is_init:
                                loh_candidates.start_candidate_list(snv_record.contig, int(snv_record.pos),
                                                                    dp, af, float(snv_record.qual))
                            else:
                                if max_skip > not_loh_sites > 0:
                                    loh_sites_count += not_loh_sites
                                not_loh_sites = 0
                                loh_candidates.push_candidates(int(snv_record.pos), dp, af, float(snv_record.qual))
                        else:
                            fails["gt"] += 1
                            not_loh_sites += 1
                            if not_loh_sites >= max_skip:
                                # save if threshold pass
                                if len(loh_candidates.pos) >= min_save and loh_per_cand >= sites_per_cand * min_alt_sites_cand:
                                    loh_candidates.set_copy_number(self.cn_neutral_coverage_med, self.ploidy)
                                    new_ids = CNV_ID.n_id_generator(existing_ids=existing_cnv_ids)
                                    existing_cnv_ids = existing_cnv_ids + new_ids
                                    loh_candidates.set_id(new_ids.pop())
                                    loh_candidates.gt_alt_prop = loh_per_cand / float(sites_per_cand)
                                    # self.loh_candidate_list.append(loh_candidates)
                                    self.loh_candidate_dict[chro].append(loh_candidates)
                                # re-start
                                sites_per_cand, loh_per_cand = 0, 0
                                not_loh_sites = 0
                                loh_candidates = LoHCandidate()
                            else:
                                sites_per_cand += 1
                    else:
                        fails["qc"] += 1
                # one last dump
                if len(loh_candidates.pos) > min_save:
                    loh_candidates.set_copy_number(self.cn_neutral_coverage_med, self.ploidy)
                    new_ids = CNV_ID.n_id_generator(existing_ids=existing_cnv_ids)
                    existing_cnv_ids = existing_cnv_ids + new_ids
                    loh_candidates.set_id(new_ids.pop())
                    loh_candidates.gt_alt_prop = loh_per_cand / float(sites_per_cand)
                    # self.loh_candidate_list.append(loh_candidates)
                    self.loh_candidate_dict[chro].append(loh_candidates)
                # log
                self.logger.debug(f'{fails}')
                if total_sites > 0:
                    self.logger.info(f'Chromosome: {chro}\t' \
                                     f'Total:{total_sites}\tLoH:{loh_sites_count}({np.round((loh_sites_count / total_sites) * 100, 2)}%)\t' \
                                     f'Rest:{total_sites - loh_sites_count}({np.round(((total_sites - loh_sites_count) / total_sites) * 100, 2)}%)')
                else:
                    self.logger.info(f'Chromosome: {chro}\tNA')
                dev_timing_chr.end(add_sep=False)
        # Dev timing ---------- #
        dev_timing.end()
        # -------------------- #

    def candidate_loh_neighboring(self, current_loh_candidate_dict):
        def merge_dist(size1, size2):
            size_mean = np.mean([size1, size2])
            # compare to 1mb
            _1mb = 1000000
            # weighted 1. by log10 of size
            ## v1
            prop_threhold = 1 / (np.log10(size_mean) ** 1.75) + ((np.log10(_1mb) / np.log10(size_mean)) / 100)
            size_merge_thr = size_mean * prop_threhold
            return size_merge_thr

        def merge_candidates(loh_candidate_list, this_cycle):
            new_list_candidates = []
            combine_list = []
            combine_list_ids = []
            merge_occurred = False
            # failed_merges = {}
            self.logger.debug(f' === {this_cycle} === ')
            for cand_index in range(0, len(loh_candidate_list)):
                next_candidate = cand_index + 1
                loh_cand = loh_candidate_list[cand_index]
                # first check if last iteration
                if next_candidate >= len(loh_candidate_list):
                    if 0 == len(combine_list):
                        new_list_candidates.append(loh_cand)
                    elif loh_cand.id in combine_list_ids:
                        loh_candidates = LoHCandidate()
                        loh_candidates.combine(combine_list, self.cn_neutral_coverage_med, self.ploidy,
                                               self.snv_vcf, self.min_snv_qual)
                        new_list_candidates.append(loh_candidates)
                    break
                loh_cand_next = loh_candidate_list[next_candidate]
                # candidate distance test
                candidate_neighboring_dist_threshold = merge_dist(loh_cand.size, loh_cand_next.size)
                candidates_dist = loh_cand_next.start - loh_cand.end
                test_candidates_dist = candidates_dist <= candidate_neighboring_dist_threshold
                # candidate proportion of ALTs
                loh_cand_region = f'{loh_cand.chromosome}:{loh_cand.start}-{loh_cand_next.end}'
                # merge_region = f'{loh_cand.chromosome}:{loh_cand.end+1}-{loh_cand_next.start-1}'
                test_gt_alt_prop = self.compute_gt_alt_prop(loh_cand_region) if test_candidates_dist else 0.0
                if test_candidates_dist and test_gt_alt_prop >= self.min_gt_alt_prop:
                    """
                    A === B
                    A,B <- to be linked
                    [A,B] init  | list(Z,A) <- add B
                    """
                    merge_occurred = True
                    if 0 == len(combine_list):
                        combine_list = [loh_cand, loh_cand_next]
                        combine_list_ids = [loh_cand.id, loh_cand_next.id]
                    else:
                        combine_list.append(loh_cand_next)
                        combine_list_ids.append(loh_cand_next.id)
                else:
                    """
                    A ===== B
                    if []    -> add A to final
                    if [A]   -> add A to final
                    if [Z,A] -> combine
                    """
                    if 0 == len(combine_list):
                        new_list_candidates.append(loh_cand)
                    elif 1 == len(combine_list):
                        loh_cand = combine_list.pop()
                        new_list_candidates.append(loh_cand)
                    elif loh_cand.id in combine_list_ids:
                        loh_candidates = LoHCandidate()
                        loh_candidates.combine(combine_list, self.cn_neutral_coverage_med, self.ploidy,
                                               self.snv_vcf, self.min_snv_qual)
                        new_list_candidates.append(loh_candidates)
                    else:
                        pass
                    combine_list = []
                    combine_list_ids = []
            return new_list_candidates, not (merge_occurred)

        # RUN
        new_candidate_list = []
        max_cycles = 500
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process=f'Candidate LoH neighboring', name=__name__,
                               debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        for contig in current_loh_candidate_dict.keys():
            no_merges = False
            current_loh_candidate_list = current_loh_candidate_dict[contig]
            dev_timing_chro = DevTiming(timing_process=f'{contig}', name=__name__, debug=self.spectre_args.as_dev)
            dev_timing_chro.start()
            new_cand = []
            for cycle in range(0, max_cycles):
                if no_merges:
                    break
                if 0 == cycle:
                    prev = len(current_loh_candidate_list)
                    new_cand, no_merges = merge_candidates(current_loh_candidate_list, cycle)
                    self.logger.debug(f'merged {prev} => {len(new_cand)} candidates')
                else:
                    prev = len(new_cand)
                    new_cand, no_merges = merge_candidates(new_cand, cycle)
                    self.logger.debug(f'merged {prev} => {len(new_cand)} candidates')
            new_candidate_list += new_cand
            dev_timing_chro.end()
        dev_timing.end()
        return new_candidate_list

    def candidate_loh_filtering(self):
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process="Candidate LoH filtering", name=__name__, debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        prety_min = 3e9
        prety_max = 0
        loh_fail = {"total": 0, "size": 0, "nSNV": 0, "gt_snv": 0}
        loh_pass = 0
        max_score = 60
        if 0 != len(self.merged_loh_candidate_list):
            self.loh_candidate_list = self.merged_loh_candidate_list
        self.snv_vcf.seek(0)
        for cand_index in range(0, len(self.loh_candidate_list)):
            loh_cand = self.loh_candidate_list[cand_index]
            # Filtering starts
            # min size
            snv_perkb_bylen = int(loh_cand.size_kb) * self.loh_min_snv_perkb
            if loh_cand.size > self.loh_min_region_size:
                # Min number of SNVs to be used
                if loh_cand.number_snvs > snv_perkb_bylen or loh_cand.number_snvs > self.loh_min_snv_total:
                    # GT ALT threshold
                    if loh_cand.gt_alt_prop >= self.min_gt_alt_prop:
                        # Update the candidate pass filter in the saved list
                        self.loh_candidate_list[cand_index].loh_pass = True
                        self.loh_candidate_list[cand_index].filter = "PASS"
                        self.loh_candidate_list[cand_index].gt = "1/1"
                        self.loh_candidate_list[cand_index].het_score = np.round(np.nanmean(loh_cand.aflist), 2)
                        self.loh_candidate_list[cand_index].quality = np.round(np.nanmean(loh_cand.quallist), 2)
                        self.loh_candidate_list[cand_index].statistics["z-score"]["score"] = self.get_score_sigmoid(
                            loh_cand)
                        self.loh_candidate_list[cand_index].statistics["z-score"][
                            "sample_score"] = self.get_score_sigmoid(loh_cand)
                        loh_pass += 1
                        # update min and max size loh events
                        if loh_cand.size < prety_min:
                            prety_min = loh_cand.size
                        if loh_cand.size > prety_max:
                            prety_max = loh_cand.size
                    else:
                        self.loh_candidate_list[
                            cand_index].filter = f'ALT GT propotion: {loh_cand.gt_alt_prop}|{self.min_gt_alt_prop}'
                        loh_fail["total"] += 1
                        loh_fail["gt_snv"] += 1
                else:
                    self.loh_candidate_list[
                        cand_index].filter = f'Number of SVs: {loh_cand.number_snvs}|{snv_perkb_bylen}/kb|{loh_cand.size_kb}'
                    loh_fail["total"] += 1
                    loh_fail["nSNV"] += 1
            else:
                self.loh_candidate_list[
                    cand_index].filter = f'LoH region size kb: {loh_cand.size_kb}|{loh_cand.number_snvs}|{snv_perkb_bylen}/kb'
                loh_fail["total"] += 1
                loh_fail["size"] += 1
        if len(self.loh_candidate_list) > 0:
            prety_min = loh_cand.pretty_dna_span(prety_min)
            prety_max = loh_cand.pretty_dna_span(prety_max)
        else:
            prety_min, prety_max = "NA", "NA"
        self.logger.info(f'Total number of loh candidates = {loh_pass + loh_fail["total"]}, after filtering:')
        self.logger.info(f'  PASS={loh_pass} | FAIL={loh_fail} | MIN_LEN={prety_min} MAX_LEN={prety_max}')
        # Dev timing ---------- #
        dev_timing.end()
        # -------------------- #

    def loh_dump(self, version=""):
        if self.spectre_args.as_dev:
            dump_file = f'{self.spectre_args.out_dir}/debug/loh_dump{version}.tsv'
            dump_file_bgz = f'{self.spectre_args.out_dir}/debug/loh_dump{version}.tsv.gz'
            loh_dump_file = open(dump_file, 'w')
            counter_out = 0
            for lohc in self.loh_candidate_list:
                loh_dump_file.write(f'{lohc.print(self.cn_neutral_coverage_med, self.ploidy)}\t' \
                                    f'{lohc.filter}\t{lohc.het_score}\t{np.round(lohc.gt_alt_prop, 3)}\n')
            loh_dump_file.close()
            self.logger.debug(f'{counter_out} LoH candidates written in file {dump_file}')
            pysam.tabix_compress(filename_in=dump_file, filename_out=dump_file_bgz, force=True)
            pysam.tabix_index(filename=dump_file_bgz, force=True, preset="bed")
            if os.path.isfile(dump_file_bgz) and os.stat(dump_file_bgz).st_size != 0:
                pass  # os.remove(dump_file)

    def loh_report(self):
        for lohc in self.loh_candidate_list:
            if lohc.loh_pass:
                self.logger.debug(lohc.print(self.cn_neutral_coverage_med, self.ploidy))

    def loh_pass_and_non_pass(self):
        pass_only = {}
        fail_only = {}
        for chro in self.spectre_args.only_chr_list:
            if chro not in pass_only:
                pass_only[chro] = []
            if chro not in fail_only:
                fail_only[chro] = []
        for lohc in self.loh_candidate_list:
            if lohc.loh_pass:
                pass_only[lohc.chromosome].append(lohc)
            else:
                fail_only[lohc.chromosome].append(lohc)
        for chro in pass_only:
            self.logger.debug(f'LOH candidates pass {chro}:  {len(pass_only[chro])}')
        return pass_only, fail_only

    def loh(self, existing_cnv_ids):
        #  > LoH candidates (quick)
        self.candidate_loh(existing_cnv_ids)
        #  > LoH debug
        # self.loh_dump(version="_v1")
        #  > LoH candidates merge
        # self.merged_loh_candidate_list = self.candidate_loh_neighboring(self.loh_candidate_list)
        self.merged_loh_candidate_list = self.candidate_loh_neighboring(self.loh_candidate_dict)
        #  > LoH filtering
        self.candidate_loh_filtering()
        #  > LoH debug
        # self.loh_dump(version="_v2")
        self.loh_dump()

    def compute_gt_alt_prop(self, loh_region):
        # compute gt_alt_prop
        # uses self.snv_vcf, self.min_snv_qual, self.gt_tag, self.gt_alt
        gt_alt_sum, gt_all_sum = 0, 0
        for snv_record in self.snv_vcf.fetch(region=loh_region):
            gt_alt_sum += 1 if (snv_record.samples.values()[0][self.gt_tag] == self.gt_alt and \
                                snv_record.qual > self.min_snv_qual) else 0
            gt_all_sum += 1
        return gt_alt_sum / float(gt_all_sum)


class LOHAnalysisCancer(SNVAnalysis):
    def __init__(self, args: SpectreCallParam, genome: dict, snv_only: bool = False):
        SNVAnalysis.__init__(self, genome=genome, args=args)
        # logger
        # self.logger = logger.setup_log(__name__, args.as_dev)
        # as_dev in args.as_dev
        self.spectre_args = args
        # params
        self.genome_info = genome
        self.snv_tumor = args.snv
        self.snv_normal = args.cancer_snv_file #args.cancer.split(",")[0]
        self.snv_tum_nor: str = ""
        self.snv_vcf_tumor = pysam.VariantFile(self.snv_tumor)
        if snv_only:
            self.file_check_cancer()
            self.snv_vcf_normal = pysam.VariantFile(self.snv_normal)
            self.snv_vcf_merge = pysam.VariantFile(self.snv_tum_nor)
            self.tumor_purity = args.tumor_purity
            header = self.snv_vcf_tumor.header.formats.keys()
        else:
            header = self.snv_vcf_tumor.header.formats.keys()
        af = "AF"  # Clair3
        vaf = "VAF"  # DeepVariant
        self.header_has_tags = self.gt_tag in header and self.dp_tag in header and (af in header or vaf in header)
        self.af_tag = af if af in header else vaf
        if not self.header_has_tags:
            self.logger.error(f'SNV file {args.snv} does not have the needed ' +
                              f'tags: GT, DP, VA/VAF, exiting with error')
            sys.exit(1)
        # they are computed from normal
        self.min_alt_af = 3 / 4
        self.min_het_af = 1 / 4
        self.av_het_af = 1 / 2
        self.alt_af_purity = 0.0

    def __repr__(self):
        return f"""
        # Basic
        args: SpectreCallParam
        genome: {self.genome_info}
        Sample ID: {self.sample_id}
        # Tumor/control
        SNV tumor: {self.snv_tumor}
        SNV control: {self.snv_normal}
        SNV merge: {self.snv_tum_nor}
        SNV VCF tumor: {self.snv_vcf_tumor}
        SNV VCF control: {self.snv_vcf_normal}
        SNV VCF merge: {self.snv_vcf_merge}
        Tumor purity: {self.tumor_purity}
        Min AF/VAF ALTs: {self.min_alt_af}
        Min AF/VAF HET: {self.min_het_af}
        Average AF/VAF HET: {self.av_het_af}
        ALT VAF by purity: {self.alt_af_purity}
        TAGS: {self.gt_tag}, {self.dp_tag}, {self.af_tag}
        # LoH and candidates
        Candidate dict: {self.loh_candidate_dict}
        Candidate list: {self.loh_candidate_list}
        Merged candidates: {self.merged_loh_candidate_list}
        # LoH Qual
        SNV/Kb: {self.loh_min_snv_perkb}
        SNV total: {self.loh_min_snv_total}
        LoH min size: {self.loh_min_region_size}
        Perfect het cover sites: {len(self.perfect_het_depth)}
        # Stats CNV
        Coverage median: {self.cn_neutral_coverage_med}
        Coverage mean: {self.cn_neutral_coverage_mean}
        Coverage stdev: {self.cn_neutral_coverage_stdev}
        Coverage q10: {self.cn_neutral_coverage_quantile10}
        Coverage q90: {self.cn_neutral_coverage_quantile90}
        # Genotypes: {self.gt_het}, {self.gt_ref}, {self.gt_alt} | {self.gt_use}
        max_abs_dev_2x: {self.max_abs_dev_2x}
        # SNV Qual
        Deviation from perfect het: {self.max_deviation_perfect_het_af}
        Perfect het VAF/AF: {self.perfect_het_af}
        SNV min QUAL: {self.min_snv_qual}
        Min coverage site: {self.min_coverage_site}
        Min VAF ALTs (Def): {self.min_hom_alt_af}
        Min Het sites: {self.min_het_chr_sites}
        Min GT ALT proportion: {self.min_gt_alt_prop}
        # Misc
        Ploidy: {self.ploidy}
        Min Contig size: {self.min_chr_length} """

    def file_check_cancer(self):
        # cancer mode => merge SNV files and use it as one
        do_file_merge = True
        self.logger.debug(f"Cancer mode => comapring tumor/normal... ")
        snv_merge = f'{self.spectre_args.out_dir}/tmp/snv_tumor_normal_merge.vcf.gz'
        self.snv_tum_nor = snv_merge
        if not os.path.exists(snv_merge) or do_file_merge:
            self.logger.debug(f"Merging SNV VCF files {self.snv_tumor}+{self.snv_normal} => {self.snv_tum_nor}")
            if not os.path.exists(snv_merge):
                cmd_aln = f'bcftools merge --force-samples --missing-to-ref --output {snv_merge} --output-type z ' + \
                          f'{self.snv_tumor}  {self.snv_normal}; bcftools index --tbi {snv_merge}'
                run_cmd = subprocess.run(cmd_aln, shell=True, capture_output=True, text=True)
                if run_cmd.stderr != "":
                    self.logger.error(run_cmd.stderr)
                    sys.exit(1)
                self.logger.debug(run_cmd.stdout)
                self.logger.info(f'SNV tumor/normal sample success. Located in {snv_merge}')
        else:
            self.logger.debug(".. exisits")

    def snv_nhet_chromosome(self):
        self.logger.debug(f'Het sites count per chromosome')
        chr_het = defaultdict(int)
        chr_alt = defaultdict(int)
        chr_all = defaultdict(int)
        cov_het = defaultdict(int)
        # go to begginging of file
        snv_af = 0.0
        self.snv_vcf_tumor.seek(0)
        for snv_record in self.snv_vcf_tumor.fetch():
            try:
                [snv] = snv_record.samples.values()
            except ValueError:
                [snv] = snv_record.samples.values()[0]
            chr_all[snv_record.chrom] += 1
            # Check if SNP record is only a single substitution
            if len(snv_record.ref) != 1 or len(snv_record.alts) != 1:
                continue

            # check for multiple AFs in snv. Only allow one
            if type(snv[self.af_tag]) == tuple:
               # continue
                if len(list(snv[self.af_tag])) > 1:
                    continue
                snv_af = list(snv[self.af_tag])[0]
            else:
                snv_af = snv[self.af_tag]

            if snv_record.qual > self.min_snv_qual and snv[self.dp_tag] > self.min_coverage_site:
                # We only expect a single sample column in the VCF
                # get only HET genotypes
                #snv_af = list(snv[self.af_tag])[0]
                if self._is_gt_het(snv):
                    if abs(self.perfect_het_af - snv_af) < self.max_deviation_perfect_het_af:
                        chr_het[snv_record.chrom] += 1
                        cov_het[snv_record.chrom] += snv[self.dp_tag]
                else:
                    if snv_af >= self.min_alt_af:
                        chr_alt[snv_record.chrom] += 1
        for chro in self.genome_info["chromosomes"]:
            chr_het_cov = cov_het[chro] / chr_het[chro] if chr_het[chro] > 0 else 0
            all_used = float(chr_alt[chro] + chr_het[chro])
            self.logger.debug(f'{chro}\t{chr_all[chro]}\t{chr_het[chro]}\t{chr_alt[chro]}\t{round(chr_het_cov, 2)}x\t' + \
                              f'{round(chr_het[chro] / all_used * 100, 2)}% het pass | ' + \
                              f'{round(chr_het[chro] / chr_all[chro] * 100, 2)}% het all') if all_used > 0 else None
        self.logger.debug(f'Use chromsomes based on proportion of het sites')
        use_this_chr_for_norm = []
        for chro in self.genome_info["chromosomes"]:
            all_used = float(chr_alt[chro] + chr_het[chro])
            if all_used > 0:
                chr_het_cov = cov_het[chro] / chr_het[chro]
                if chr_het[chro] / all_used > self.min_het_chr_sites:
                    use_this_chr_for_norm.append(chro)
        self.logger.debug(use_this_chr_for_norm)
        return use_this_chr_for_norm

    def snv_qc_filter(self, tumor: pysam.VariantRecordSample, control: pysam.VariantRecordSample):
        # tumor 1/1 && control 0/1
        # tumor 0/1 && control 0/1 => tumor VAF > controlVAF
        # control 1/1 NOT
        # anly 0/0 || ./. NOT
        # TODO: include tumor purity
        # === ALT ===
        if type(tumor[self.af_tag]) == tuple or type(control[self.af_tag]) == tuple:
            return False
        tumor_gt = tumor[self.gt_tag]
        tumor_vaf = tumor[self.af_tag]
        control_gt = control[self.gt_tag]
        control_vaf = control[self.af_tag]
        if tumor_gt == self.gt_alt:
            if tumor_vaf < self.alt_af_purity:  # <== tumor purity included here
                return False
            if control_gt != self.gt_het:
                return False
            if tumor_vaf <= control_vaf:
                return False
            return True
        # === HET ===
        elif tumor_gt == self.gt_het:
            if tumor_vaf < self.min_het_af:
                return False
            if control_gt != self.gt_het:
                return False
            if tumor_vaf <= control_vaf:
                return False
            return True
        else:
            return False

    def snv_vaf_ranges_normal(self):
        self.snv_vcf_normal.reset()
        snv_hets = []
        snv_alts = []
        SNVStats = collections.namedtuple('SNV_VAF', ['mean', 'stdev'])
        for contigs in self.snv_vcf_normal.header.contigs.items():
            chro, chro_info = contigs
            chro = str(chro)
            if chro_info.length > self.min_chr_length and chro in self.spectre_args.only_chr_list:
                self.logger.debug(f'Normal samples chr {chro}')
                # start analysis
                for snv_record in self.snv_vcf_normal.fetch(region=chro):
                    if snv_record.qual > self.min_snv_qual:
                        try:
                            [snv_normal] = snv_record.samples.values()
                        except ValueError:
                            snv_normal = snv_record.samples.values()[0]
                        if type(snv_normal[self.gt_tag]) != tuple:
                            break
                        if snv_normal[self.gt_tag] == self.gt_het:
                            snv_hets.append(snv_normal[self.af_tag])
                        elif snv_normal[self.gt_tag] == self.gt_alt:
                            snv_alts.append(snv_normal[self.af_tag])
        het_stats = SNVStats(np.nanmean(np.array(snv_hets)), np.nanstd(np.array(snv_hets)))
        alt_stats = SNVStats(np.nanmean(np.array(snv_alts)), np.nanstd(np.array(snv_alts)))
        n_stdev_use = 2
        self.min_alt_af = alt_stats.mean - (n_stdev_use * alt_stats.stdev)
        self.av_het_af = het_stats.mean
        self.min_het_af = het_stats.mean - (n_stdev_use * het_stats.stdev)
        self.logger.debug(f'HET: {het_stats} | {self.min_het_af}')
        self.logger.debug(f'ALT: {alt_stats} | {self.min_alt_af}')

    def set_vaf_tumor_purity(self):
        """
          Tumor VAF with tumor purity < 100% can be calculated as follows:
          for a given SNP the contribution of the tumor is T*p and the contribution
          of the normal is N*(1-p), meaning for 100% tumor the VAF is only determined
          by the tumor sample. VAF are not fixed, they are a distribution, We assume that
          the underlying distribution of values (not the number of ALT SNPs) is similar to
          the normal, which is 100% 'pure'. We get the VAF distribution of ALTs (1/1) and
          HETs (0/1) from the normal sample (mean and stdev) and used them to compute the
          thresholds for ALT = mean(alt)-(2*stdev(alt)) as the lower bound for ALTs and for
          HET = mean(het)-(2*stdev(het)) with default values of 0.75 and 0.25 respectively.
          Then, T*p is the lower bound of the ALT times the provided tumor purity and N*(1-p)
          is the mean(het) times one minus the provided tumor purity
        """
        self.alt_af_purity = (self.min_alt_af * self.tumor_purity) + (self.av_het_af * (1 - self.tumor_purity))

    def candidate_loh_purity(self, existing_cnv_ids):
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process="Candidate LoH selection (cancer)", name=__name__,
                               debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        # go to start of VCF
        self.snv_vcf_tumor.reset()
        self.snv_vcf_merge.reset()
        # working variables
        max_skip = 2
        min_save = 10
        # proportion of ALT vs HET sites in candidate
        min_alt_sites_cand = 0.70
        fails = {"qc": 0, "gt": 0, "good": 0}
        for contigs in self.snv_vcf_tumor.header.contigs.items():
            chro, chro_info = contigs
            chro = str(chro)
            if chro_info.length > self.min_chr_length and chro in self.spectre_args.only_chr_list:
                # init dict
                if chro not in self.loh_candidate_dict:
                    self.loh_candidate_dict[chro] = []
                # candidate start
                loh_candidates = LoHCandidate(cancer_flag=True)
                total_sites = 0
                not_loh_sites, loh_sites_count = 0, 0
                loh_per_cand, sites_per_cand = 0, 0
                # timitng per chr
                dev_timing_chr = DevTiming(timing_process=f' {chro}', name=__name__, debug=self.spectre_args.as_dev)
                dev_timing_chr.start()
                for snv_record in self.snv_vcf_merge.fetch(region=chro):
                    if (snv_record.qual if snv_record.qual is not None else 0) > self.min_snv_qual:
                        try:
                            [snv_tumor, snv_normal] = snv_record.samples.values()
                        except ValueError:
                            self.logger.error(f'Marlformatted VCF: {self.snv_tum_nor}. It should contain two samples')
                            sys.exit(1)
                        if type(snv_tumor[self.gt_tag]) != tuple and type(snv_normal[self.gt_tag]) != tuple:
                            self.logger.error(f'Marlformatted VCF: {self.snv_tum_nor}. GT format error')
                            sys.exit(1)
                        if self.snv_qc_filter(snv_tumor, snv_normal):
                            total_sites += 1
                            dp, gt, af = int(snv_tumor[self.dp_tag]), snv_tumor[self.gt_tag], float(
                                snv_tumor[self.af_tag])
                            if gt == self.gt_alt or (gt == self.gt_het and af >= self.alt_af_purity):
                                fails["good"] += 1
                                loh_sites_count += 1
                                loh_per_cand += 1
                                sites_per_cand += 1
                                snv_record_qual = float(snv_record.qual if snv_record.qual is not None else 0)
                                if not loh_candidates.is_init:
                                    loh_candidates.start_candidate_list(snv_record.contig, int(snv_record.pos),
                                                                        dp, af, snv_record_qual)
                                else:
                                    if max_skip > not_loh_sites > 0:
                                        loh_sites_count += not_loh_sites
                                    not_loh_sites = 0
                                    loh_candidates.push_candidates(int(snv_record.pos), dp, af, snv_record_qual)
                            else:
                                fails["gt"] += 1
                                not_loh_sites += 1
                                if not_loh_sites >= max_skip:
                                    # save if threshold pass
                                    if len(loh_candidates.pos) >= min_save and loh_per_cand >= sites_per_cand * min_alt_sites_cand:
                                        loh_candidates.set_copy_number(self.cn_neutral_coverage_med, self.ploidy)
                                        new_ids = CNV_ID.n_id_generator(existing_ids=existing_cnv_ids)
                                        existing_cnv_ids = existing_cnv_ids + new_ids
                                        loh_candidates.set_id(new_ids.pop())
                                        loh_candidates.gt_alt_prop = loh_per_cand / float(sites_per_cand)
                                        self.loh_candidate_dict[chro].append(loh_candidates)
                                    # re-start
                                    sites_per_cand, loh_per_cand = 0, 0
                                    not_loh_sites = 0
                                    loh_candidates = LoHCandidate(cancer_flag=True)
                                else:
                                    sites_per_cand += 1
                        else:
                            fails["qc"] += 1
                    else:
                        fails["qc"] += 1
                # one last dump
                if len(loh_candidates.pos) > min_save:
                    loh_candidates.set_copy_number(self.cn_neutral_coverage_med, self.ploidy)
                    new_ids = CNV_ID.n_id_generator(existing_ids=existing_cnv_ids)
                    existing_cnv_ids = existing_cnv_ids + new_ids
                    loh_candidates.set_id(new_ids.pop())
                    loh_candidates.gt_alt_prop = loh_per_cand / float(sites_per_cand)
                    self.loh_candidate_dict[chro].append(loh_candidates)
                # log
                self.logger.debug(f'{fails}')
                if total_sites > 0:
                    self.logger.info(f'Chromosome: {chro}\t' \
                                     f'Total sites:{total_sites}\tLoH-like:{loh_sites_count}({np.round((loh_sites_count / total_sites) * 100, 2)}%)\t' \
                                     f'Rest:{total_sites - loh_sites_count}({np.round(((total_sites - loh_sites_count) / total_sites) * 100, 2)}%)')
                else:
                    self.logger.info(f'Chromosome: {chro}\tNA')
                dev_timing_chr.end(add_sep=False)
        # Dev timing ---------- #
        dev_timing.end()
        # -------------------- #

    def candidate_lohp_neighboring(self, current_loh_candidate_dict):
        def merge_dist(size1, size2):
            size_mean = np.mean([size1, size2])
            # compare to 1mb
            _1mb = 1000000
            # weighted 1. by log10 of size
            ## v1
            prop_threhold = 1 / (np.log10(size_mean) ** 1.75) + ((np.log10(_1mb) / np.log10(size_mean)) / 100)
            size_merge_thr = size_mean * prop_threhold
            return size_merge_thr

        def merge_candidates(loh_candidate_list, this_cycle):
            new_list_candidates = []
            combine_list = []
            combine_list_ids = []
            merge_occurred = False
            test_af_alt = 0.0
            # failed_merges = {}
            self.logger.debug(f' === {this_cycle} === ')
            for cand_index in range(0, len(loh_candidate_list)):
                next_candidate = cand_index + 1
                loh_cand = loh_candidate_list[cand_index]
                # first check if last iteration
                if next_candidate >= len(loh_candidate_list):
                    if 0 == len(combine_list):
                        new_list_candidates.append(loh_cand)
                    elif loh_cand.id in combine_list_ids:
                        loh_candidates = LoHCandidate(cancer_flag=True)
                        self.logger.debug(f'{combine_list_ids} | {np.nanmean(loh_cand.aflist)}')
                        loh_candidates.combine(combine_list, self.cn_neutral_coverage_med, self.ploidy,
                                               self.snv_vcf_merge, self.min_snv_qual)
                        new_list_candidates.append(loh_candidates)
                    break
                loh_cand_next = loh_candidate_list[next_candidate]
                # candidate distance test
                candidate_neighboring_dist_threshold = merge_dist(loh_cand.size, loh_cand_next.size)
                candidates_dist = loh_cand_next.start - loh_cand.end
                test_candidates_dist = candidates_dist <= candidate_neighboring_dist_threshold
                # candidate proportion of ALTs
                loh_cand_region_2merge = f'{loh_cand.chromosome}:{loh_cand.end}-{loh_cand_next.start}'
                # merge_region = f'{loh_cand.chromosome}:{loh_cand.end+1}-{loh_cand_next.start-1}'
                test_af_alt = self.compute_af_alt(loh_cand_region_2merge, loh_cand.aflist + loh_cand_next.aflist)
                if test_candidates_dist and test_af_alt > self.alt_af_purity:
                    self.logger.debug(f'{test_af_alt} > {self.alt_af_purity}')
                    """
                    A === B
                    A,B <- to be linked
                    [A,B] init  | list(Z,A) <- add B
                    """
                    merge_occurred = True
                    if 0 == len(combine_list):
                        combine_list = [loh_cand, loh_cand_next]
                        combine_list_ids = [loh_cand.id, loh_cand_next.id]
                    else:
                        combine_list.append(loh_cand_next)
                        combine_list_ids.append(loh_cand_next.id)
                else:
                    """
                    A ===== B
                    if []    -> add A to final
                    if [A]   -> add A to final
                    if [Z,A] -> combine
                    """
                    if 0 == len(combine_list):
                        new_list_candidates.append(loh_cand)
                    elif 1 == len(combine_list):
                        loh_cand = combine_list.pop()
                        new_list_candidates.append(loh_cand)
                    elif loh_cand.id in combine_list_ids:
                        loh_candidates = LoHCandidate(cancer_flag=True)
                        loh_candidates.combine(combine_list, self.cn_neutral_coverage_med, self.ploidy,
                                               self.snv_vcf_merge, self.min_snv_qual)
                        new_list_candidates.append(loh_candidates)
                    else:
                        pass
                    combine_list = []
                    combine_list_ids = []
            return new_list_candidates, not (merge_occurred)

        # RUN
        new_candidate_list = []
        max_cycles = 500
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process=f'Candidate LoH neighboring (cancer)', name=__name__,
                               debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        for contig in current_loh_candidate_dict.keys():
            no_merges = False
            current_loh_candidate_list = current_loh_candidate_dict[contig]
            dev_timing_chro = DevTiming(timing_process=f'{contig}', name=__name__, debug=self.spectre_args.as_dev)
            dev_timing_chro.start()
            new_cand = []
            for cycle in range(0, max_cycles):
                if no_merges:
                    break
                if 0 == cycle:
                    prev = len(current_loh_candidate_list)
                    new_cand, no_merges = merge_candidates(current_loh_candidate_list, cycle)
                    self.logger.debug(f'merged {prev} => {len(new_cand)} candidates')
                else:
                    prev = len(new_cand)
                    new_cand, no_merges = merge_candidates(new_cand, cycle)
                    self.logger.debug(f'merged {prev} => {len(new_cand)} candidates')
            new_candidate_list += new_cand
            dev_timing_chro.end()
        dev_timing.end()
        return new_candidate_list

    def candidate_lohp_filtering(self):
        # === DUMP start ===
        if self.spectre_args.as_dev:
            version = f'{self.sample_id}_{int(self.tumor_purity * 100):03d}p'
            debug_dir = f'{self.spectre_args.out_dir}/debug/'
            if not os.path.exists(debug_dir):
                os.mkdir(debug_dir)
            dump_file = f'{self.spectre_args.out_dir}/debug/loh_dump_{version}.tsv'
            dump_file_bgz = f'{self.spectre_args.out_dir}/debug/loh_dump_{version}.tsv.gz'
            loh_dump_file = open(dump_file, 'w')
        # ==================
        # Dev timing ---------- #
        dev_timing = DevTiming(timing_process="Candidate LoH filtering", name=__name__, debug=self.spectre_args.as_dev)
        dev_timing.start()
        # -------------------- #
        prety_min = 3e9
        prety_max = 0
        loh_fail = {"total": 0, "size": 0, "nSNV": 0, "gt_snv": 0}
        loh_pass = 0
        max_score = 60
        if 0 != len(self.merged_loh_candidate_list):
            self.loh_candidate_list = self.merged_loh_candidate_list
        for cand_index in range(0, len(self.loh_candidate_list)):
            loh_cand = self.loh_candidate_list[cand_index]
            # Filtering starts
            # min size
            snv_perkb_bylen = int(loh_cand.size_kb) * self.loh_min_snv_perkb
            if loh_cand.size > self.loh_min_region_size:
                # Min number of SNVs to be used
                if loh_cand.number_snvs > snv_perkb_bylen or loh_cand.number_snvs > self.loh_min_snv_total:
                    # GT ALT threshold
                    self.logger.debug(f'{loh_cand.id} | {loh_cand.af}')
                    if loh_cand.af >= self.alt_af_purity:
                        # Update the candidate pass filter in the saved list
                        self.loh_candidate_list[cand_index].loh_pass = True
                        self.loh_candidate_list[cand_index].filter = "PASS"
                        self.loh_candidate_list[cand_index].gt = "1/1"
                        self.loh_candidate_list[cand_index].het_score = np.round(np.nanmean(loh_cand.aflist), 2)
                        self.loh_candidate_list[cand_index].quality = np.round(np.nanmean(loh_cand.quallist), 2)
                        self.loh_candidate_list[cand_index].statistics["z-score"]["score"] = self.get_score_sigmoid(
                            loh_cand)
                        self.loh_candidate_list[cand_index].statistics["z-score"][
                            "sample_score"] = self.get_score_sigmoid(loh_cand)
                        loh_pass += 1
                        # update min and max size loh events
                        if loh_cand.size < prety_min:
                            prety_min = loh_cand.size
                        if loh_cand.size > prety_max:
                            prety_max = loh_cand.size
                    else:
                        self.loh_candidate_list[
                            cand_index].filter = f'ALT GT propotion: {loh_cand.af}|{self.alt_af_purity}'
                        loh_fail["total"] += 1
                        loh_fail["gt_snv"] += 1
                else:
                    self.loh_candidate_list[
                        cand_index].filter = f'Number of SVs: {loh_cand.number_snvs}|{snv_perkb_bylen}/kb|{loh_cand.size_kb}'
                    loh_fail["total"] += 1
                    loh_fail["nSNV"] += 1
            else:
                self.loh_candidate_list[
                    cand_index].filter = f'LoH region size kb: {loh_cand.size_kb}|{loh_cand.number_snvs}|{snv_perkb_bylen}/kb'
                loh_fail["total"] += 1
                loh_fail["size"] += 1
            if self.spectre_args.as_dev:
                loh_dump_file.write(f'{loh_cand.print(self.cn_neutral_coverage_med, self.ploidy)}\t'
                                    f'{self.loh_candidate_list[cand_index].filter}\t{loh_cand.het_score}\t'
                                    f'{np.round(loh_cand.gt_alt_prop, 3)}\t{np.round(loh_cand.af, 3)}\n')
        if len(self.loh_candidate_list) > 0:
            prety_min = loh_cand.pretty_dna_span(prety_min)
            prety_max = loh_cand.pretty_dna_span(prety_max)
        else:
            prety_min, prety_max = "NA", "NA"
        self.logger.info(f'Total number of loh candidates = {loh_pass + loh_fail["total"]}, after filtering:')
        self.logger.info(f'  PASS={loh_pass} | FAIL={loh_fail} | MIN_LEN={prety_min} MAX_LEN={prety_max}')
        # Dev timing ---------- #
        dev_timing.end()
        # -------------------- #
        # === DUMP close ===
        if self.spectre_args.as_dev:
            loh_dump_file.close()
            pysam.tabix_compress(filename_in=dump_file, filename_out=dump_file_bgz, force=True)
            pysam.tabix_index(filename=dump_file_bgz, force=True, preset="bed")
            if os.path.isfile(dump_file_bgz) and os.stat(dump_file_bgz).st_size != 0:
                os.remove(dump_file)

    def compute_af_alt(self, loh_region_2merge, loh_sites_af):
        # compute af_alt_prop
        # uses self.snv_vcf_merge, self.min_snv_qual, self.gt_tag, self.gt_alt
        site_count, af_2merge = 0, 0.0
        for snv_record in self.snv_vcf_merge.fetch(region=loh_region_2merge):
            [snv_tumor, _] = snv_record.samples.values()
            if (snv_record.qual if snv_record.qual is not None else 0) > self.min_snv_qual and \
                    snv_tumor[self.gt_tag] != self.gt_ref and snv_tumor[self.gt_tag] in self.gt_use and \
                    type(snv_tumor[self.af_tag]) != tuple:
                # self.snv_qc_filter(snv_tumor, snv_normal)
                site_count += 1
                af_2merge += snv_tumor[self.af_tag]
        loh_cand_af = sum([x for x in loh_sites_af])
        af_merged_region = (loh_cand_af + af_2merge) / (len(loh_sites_af) + site_count)
        return af_merged_region

    def close_handles(self):
        self.snv_vcf_tumor.close() if self.snv_vcf_tumor.is_open else None
        self.snv_vcf_normal.close() if self.snv_vcf_normal.is_open else None
        self.snv_vcf_merge.close() if self.snv_vcf_merge.is_open else None

    def loh_purity(self, existing_cnv_ids):
        self.logger.debug("Starting")
        self.snv_vaf_ranges_normal()  # based on normal
        self.set_vaf_tumor_purity()
        #  > LoH candidates (quick)
        self.candidate_loh_purity(existing_cnv_ids)
        #  > LoH candidates merge
        self.merged_loh_candidate_list = self.candidate_lohp_neighboring(self.loh_candidate_dict)
        #  > LoH filtering
        self.candidate_lohp_filtering()
        #  Close and exit
        self.close_handles()
