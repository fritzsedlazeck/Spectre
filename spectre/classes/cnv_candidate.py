import numpy as np


class CNVCandidate(object):
    def __init__(self, sample_origin="", bin_size=1000):
        self.chromosome = ""
        self.start = 0
        self.end = 0
        self.size = 0
        self.bin_size = int(bin_size)
        self.pos = []
        self.cov = []
        self.normalization_value = 1.0
        # self.raw_cov = []
        self.type = ""
        self.cn_status = np.nan
        self.gt = "0/0"
        self.median_cov_norm = np.nan
        self.median_raw_cov = np.nan
        self.size_kb = np.nan
        self.is_init = False
        self.filter = set()
        self.quality = "."
        # Thresholding
        self.dynamic_threshold = 2.0
        # logging
        self.id = ""
        self.rejection_reason = ""
        #
        self.het_score = float()  # makes sense from 0-1
        self.statistics = {}
        self.support_cnv_calls = {}
        self.sample_origin = sample_origin  # e.g. hg002
        self.merged_sample_references = set()
        # SV support from SNFJ data
        self.sv_support = False
        self.closest_start_breakpoint = "."
        self.closest_end_breakpoint = "."
        self.supporting_cnv = ""
        # superseded by this candidate
        self.merged_sample = False  # if this candidate is a merged candidate and has been superseded by another CNV
        self.merge_round = [] # holds information when merging occurred ... last entry is the final round where merging
                              # onto this sample occurred
        self.snv_mafs = []
        self.snv_lookup_region = ("",0,0)  # (chromosome, start, end) - used to lookup SNVs in the region of this CNV candidate
        self.snv_filtered = False  # indicates if SNV file has been used to filter this CNV candidate
        self.has_been_trimmed = False # Indicates if the CNV candidate has been trimmed (potential overmerged)

        self.has_been_split_off = False # Indicates if the CNV candidate has been split off (potential overmerged)
        self.split_off_from_id = ""  # ID from where the CNV has been split off
        self.split_cnt = 0  # number of times this CNV has been split off
        self.has_split_off_cnt = 0  # number of CNVs that have been split off from this CNV

    def push_candidates(self, chromosome, cnv_pos_cand_list, cnv_cov_cand_list, cnv_type):
        self.chromosome = chromosome
        self.pos = cnv_pos_cand_list
        self.start = int(self.pos[0])
        self.end = int(self.pos[-1])
        self.size = self.end - self.start
        self.size_kb = int((self.end - self.start) / self.bin_size)
        self.cov = cnv_cov_cand_list
        # self.raw_cov = cnv_raw_cov_cand_list
        [self.cn_status, self.median_cov_norm] = self.set_copy_number_status(cnv_cov_cand_list)
        self.median_raw_cov = np.nanmedian(self.median_cov_norm * self.normalization_value)
        self.set_gt()
        self.type = cnv_type
        self.is_init = True

    def add_candidates(self, cnv_cand_pos, cnv_cand_cov, cnv_id, cnv_merged_ids, push_front=False):

        if push_front:
            self.pos = list(cnv_cand_pos) + list(self.pos)
            self.cov = list(cnv_cand_cov) + list(self.cov)
        else:
            self.pos = list(self.pos) + list(cnv_cand_pos)
            self.cov = list(self.cov) + list(cnv_cand_cov)
        self.start = int(self.pos[0])
        self.end = int(self.pos[-1])
        self.size = self.end - self.start
        self.size_kb = int((self.end - self.start) / self.bin_size)
        self.median_cov_norm = np.nanmedian(self.cov)
        # self.raw_cov = list(self.raw_cov) + list(cnv_cand_raw_cov)
        self.median_raw_cov = self.median_cov_norm * self.normalization_value
        self.merged_sample_references.add(cnv_id)
        self.merged_sample_references |= cnv_merged_ids  # "|" joins sets

    def add_scaffold_candidate(self, scaf_start: int, scaf_end: int, scaf_cov: list, scaf_pos: list):
        # insert coverage and positions of scaffold into candidate between scaf_start and scaf_end in self.cov and self.pos

        # instert coverage
        self.cov = self.cov[:scaf_start] + scaf_cov + self.cov[scaf_end:]
        # insert positions
        self.pos = self.pos[:scaf_start] + scaf_pos + self.pos[scaf_end:]

        pass

    def set_gt(self):
        if self.cn_status == 0 or self.cn_status == 4:
            self.gt = "1/1"
        elif self.cn_status == 1 or self.cn_status == 3:
            self.gt = "0/1"
        elif self.cn_status == 2:
            self.gt = "0/0"
        else:
            self.gt = "./."

    def get_bi_allelic_freq_from_gt(self) -> tuple:
        """
        Calculate bi-allelic frequency from self.gt string. Following the / convention of 0/1, 1/0, 0/0, 1/1.
        return: (REF_FREQ, ALT_FREQ)
        """
        alleles = self.gt.split('/')
        ref_cnt, alt_cnt = alleles.count('0'), alleles.count('1')
        total_alleles = ref_cnt + alt_cnt

        # No GT detected
        if total_alleles == 0:
            return 0.0, 0.0

        ref_freq = ref_cnt / total_alleles
        alt_freq = alt_cnt / total_alleles

        return ref_freq, alt_freq

    def median_coverage_candidates_merged(self):
        if len(self.cov) > 0:
            self.median_cov_norm = np.nanmedian(self.cov)
        else:
            self.median_cov_norm = 0.0

    def set_id(self, id: str):
        self.id = f"Spectre.{self.type}.{id}"

    @staticmethod
    def set_copy_number_status(candidate_coverage):
        median_candidates_coverage = np.nanmedian(candidate_coverage)
        if median_candidates_coverage == np.inf or median_candidates_coverage == np.nan:
            return [2, 2.0]  # we are working with diploid data
            # one for regular signal ... inf can not be a valid CN state
        # copy number state is given by integer type conversion of the float value median coverage, e.g. 1.51-> 1
        return [int(round(median_candidates_coverage, 0)), median_candidates_coverage]

    def set_final_cn_status(self):
        possible_cn = np.nanmean(self.cov)
        self.rejection_reason += f"CNV eval adjusting CN status from {self.cn_status} to {round(possible_cn, 0)}; "
        self.cn_status = round(possible_cn, 0)

    def get_number_of_merged_samples(self) -> int:
        x = 0
        # count number of samples in self.support_cnv_calls which have True as a value for merged_sample
        for sample in self.support_cnv_calls:
            for cnv in self.support_cnv_calls[sample]:
                if cnv.merged_sample:
                    x += 1
        return x

    def trim_cnv(self, new_start_position, new_end_position):
        """
        Trim the CNV candidate to the new start and end position
        :param new_start_position: new start position
        :param new_end_position: new end position
        :return:
        """
        self.has_been_trimmed = True
        self.start = new_start_position
        self.end = new_end_position
        self.size = self.end - self.start
        self.size_kb = int((self.end - self.start) / self.bin_size)
        self.cov = [x for i, x in enumerate(self.cov) if new_start_position <= self.pos[i] <= new_end_position]
        self.pos = [x for x in self.pos if new_start_position <= x <= new_end_position]
        # Update the median coverage
        # self.median_cov_norm = np.nanmedian(self.cov)
        [self.cn_status, self.median_cov_norm] = self.set_copy_number_status(self.cov)

        self.set_gt()



    # functions required to use this object as a key in a dictionary
    def __hash__(self):
        return hash(self.id)

    def __eq__(self, other):
        return hash(self.id) == hash(other.id)
