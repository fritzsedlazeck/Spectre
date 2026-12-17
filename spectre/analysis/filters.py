import numpy as np
import pandas as pd
import pysam
import os

from spectre.analysis.snv_analysis import SNVAnalysis
from spectre.libs.unidip.unidip import UniDip
from spectre.util import logger


class Filters(object):
    def __init__(self, coverage_analysis, blacklist, bin_size=1000, min_cnv_len=100000, sd_similarity_factor=2,
                 cnv_metrics=None, snv_file_path="", genome_info=None, spectre_args=None, as_dev=False):
        self.logger = logger.setup_log(__name__, as_dev)

        self.coverage_analysis = coverage_analysis
        self.blacklist = blacklist
        self.bin_size = bin_size
        self.min_cnv_len = min_cnv_len
        self.cnv_metrics = cnv_metrics
        self.min_value_positions = self.bin_size * 10
        self.tmp_pre_cnv = None
        self.tmp_post_cnv = None
        self.min_cov_len = self.__get_min_cov_len(filter_factor=0.5)

        # Size at which different filters can be applied if cnvs are smaller than this size
        self.small_cnv_size_threshold = 1000000  # 100kb

        self.genome_info = genome_info
        self.spectre_args = spectre_args

        # Determines how far the mean of the CNV is allowed to be from the mean of the surrounding coverage
        self.sd_similarity_factor = sd_similarity_factor

        # SNV
        self.snv_file_path = snv_file_path
        self.snv_concordance_p = 0.99  # Requires at least 95% of the SNPs to match the CNV GT for the rescue filter bi-allelic frequency to pass
        self.snv_analsyis = None

        self.__load_snv_file()
        self.mBAF = self.__get_expected_mbafs_from_cn(n_cn=3) # Get expected minor b allele frequencies (mBAF) for different copy number (CN) states
        self.mBAF_max_deviation = 0.20  # Maximum deviation from the expected mBAF for the rescue filter bi-allelic frequency to pass

        # DEV mode
        self.as_dev = as_dev
        pass

    def __trim_cnv(self, cnv):
        """
                Trims the CNVs that potentially have been overmerged. Using the CNV candidates internal coverage values to
                determine the actual start and end of the CNV. The middle of the CNV is determined by TODO

                 The CNV coverage is compared against the strict DEL/DUP
                thresholds. Due to the nature of noise, coverage is allowed to be within the strict DEL/DUP thresholds for n
                steps without being trimmed. If the CNV coverage dips below/above the strict DEL/DUP thresholds, the trimming
                will be tried at the next crossing of the strict DEL/DUP thresholds.
                """
        n_steps = 5
        window_size = 5
        cn_neutral_state = 2

        # check if cnv is smaller than 100kb
        if cnv.size > self.small_cnv_size_threshold:
            self.logger.debug(f"CNV {cnv.id} @ {cnv.chromosome}:{cnv.start}-{cnv.end} is bigger than "
                              f"{self.small_cnv_size_threshold} bp. Skipping trimming.")
            return False
        self.logger.debug(f"Trimming CNV {cnv.id} @ {cnv.chromosome}:{cnv.start}-{cnv.end} with size {cnv.size} bp")

        df_cnv_cov_pos = pd.DataFrame({"cov": cnv.cov, "pos": cnv.pos})
        # Check if CNV coverage has at least window_size values
        if len(df_cnv_cov_pos) < window_size:
            self.logger.debug(f"CNV {cnv.id} @ {cnv.chromosome}:{cnv.start}-{cnv.end} has less than {window_size} "
                              f"coverage values. Skipping trimming.")
            return False
        # Calculate the mean of the coverage with a sliding window of 3
        cnv_cov_mean = list(self.__sliding_window_mean(cnv.cov, window_size)) + [cn_neutral_state] * (window_size - 1)
        df_cnv_cov_pos["cnv_cov_mean"] = cnv_cov_mean
        cnv_cov_mean_min = np.nanmin(cnv_cov_mean)
        if cnv_cov_mean_min <= 0:
            # Can not perform trimming if the mean is 0
            self.logger.debug(f"No trimming possible for CNV {cnv.id} @ {cnv.chromosome}:{cnv.start}-{cnv.end}")
            return False

        cnv_cov_mean_min_idx = df_cnv_cov_pos['cnv_cov_mean'].idxmin()
        strict_cnv_cov_threshold = self.cnv_metrics.chrom_del_dup_thresholds[cnv.chromosome]["strict"][str(cnv.type).lower()]
        new_cnv_start_position = self.__trim_cnv_left_position(cnv=cnv,
                                                               strict_cnv_cov_threshold=strict_cnv_cov_threshold,
                                                               cnv_cov_middle=cnv_cov_mean_min_idx,
                                                               n_steps=n_steps)
        new_cnv_end_position = self.__trim_cnv_right_position(cnv=cnv,
                                                              strict_cnv_cov_threshold=strict_cnv_cov_threshold,
                                                              cnv_cov_middle=cnv_cov_mean_min_idx,
                                                              n_steps=n_steps)
        # TODO: Check if merge position is the actual position and not the index. If it is the index then we need to get
        #  the position from the dataframe with index lookup
        cnv.trim_cnv(new_start_position=new_cnv_start_position, new_end_position=new_cnv_end_position)
        return True


    # Walk over the CNV with a sliding window of 3 and calculate the mean
    def __sliding_window_mean(self, data, window_size):
        return np.convolve(data, np.ones(window_size), 'valid') / window_size

    def __trim_cnv_right_position(self, cnv, strict_cnv_cov_threshold, cnv_cov_middle, n_steps:int=5) -> int:
        cnt = 0
        new_cnv_end_position = cnv.pos[cnv_cov_middle]
        for pos, cov in zip(cnv.pos[cnv_cov_middle:], cnv.cov[cnv_cov_middle:]):
            if cnt >= n_steps:
                break
            # Determine if the CNV is a deletion (DEL) or duplication (DUP)
            if cnv.type == "DEL":
                if cov <= strict_cnv_cov_threshold:
                    new_cnv_end_position = pos # Position is under/over the strict threshold
                    cnt = 0
                else:
                    cnt += 1
            else:
                # DUP
                if cov >= strict_cnv_cov_threshold:
                    new_cnv_end_position = pos # Position is under/over the strict threshold
                    cnt = 0
                else:
                    cnt += 1
        return new_cnv_end_position

    def __trim_cnv_left_position(self, cnv, strict_cnv_cov_threshold, cnv_cov_middle, n_steps:int=5) -> int:
        cnt = 0
        new_cnv_start_position = cnv.pos[cnv_cov_middle]
        for pos, cov in reversed(list(zip(cnv.pos[:cnv_cov_middle], cnv.cov[:cnv_cov_middle]))):
            if cnt > n_steps:
                break
            # Determine if the CNV is a deletion (DEL) or duplication (DUP)
            if cnv.type == "DEL":
                # DEL
                if cov <= strict_cnv_cov_threshold:
                    new_cnv_start_position = pos # Position is under/over the strict threshold
                    cnt = 0
                else:
                    cnt += 1 # Starting to count if CNV coverage is above the strict threshold
            else:
                # DUP
                if cov >= strict_cnv_cov_threshold: # Position is under/over the strict threshold
                    new_cnv_start_position = pos
                    cnt = 0
                else:
                    cnt += 1 # Starting to count if CNV coverage is below the strict threshold
        return new_cnv_start_position


    def __get_expected_mbafs_from_cn(self, n_cn:int=8)-> dict[str, list[float]]:
        """
        Calculates the expected minor b allele frequency (mBAF) for different copy number (CN) states.
        :param n_cn: Number of max copy numbers to be pre-calculated.
        :return: List of expected MAFs for CN states 0 to 8.
        """
        cns = list(range(2, n_cn + 1))  # copy numbers
        expected_mBAF = {'0': [0.0, 1.0], '1': [0.0, 1.0]}
        for cn in cns:
            for c in range(1, cn):
                #if round(c / cn, 3) <= 0.5:
                if f"{cn}" not in expected_mBAF.keys():
                    expected_mBAF[f"{cn}"] = []
                expected_mBAF[f"{cn}"].append(round(c / cn, 3))
        return expected_mBAF

    def __load_snv_file(self):
        """
        Checks if the file exists. If yes it loads it.
        """
        if self.snv_file_path == "":
            self.logger.debug(
                "No SNV file path given. Skipping SNV file loading for bi-allelic frequency rescue filter.")
            return False
        if not os.path.exists(self.snv_file_path):
            self.logger.error(
                f"SNV file path {self.snv_file_path} does not exist. Skipping SNV file loading for bi-allelic frequency rescue filter.")
            return False

        # Can load the file
        try:
            #self.logger.warning("USING SNV FILE FOR TESTING: " + self.snv_file_path)
            #self.logger.warning("USING SNV FILE FOR TESTING: " + self.snv_file_path)
            #self.logger.warning("USING SNV FILE FOR TESTING: " + self.snv_file_path)
            #self.snv_file = pysam.VariantFile(self.snv_file_path)
            self.spectre_args.snv = self.snv_file_path
            self.snv_analsyis = SNVAnalysis(genome=self.genome_info, args=self.spectre_args)
            return True

        except Exception as e:
            self.logger.error(f"Could not load SNV file {self.snv_file_path}. Error: {e}")
            return False

    def cnv_passed_all_filters(self, cnv) -> tuple:
        #while retry_cnv_cnt <= 1:
        overwrite = False
        filter_pass = {}
        retry_cnv = False

        # self.__trim_cnv(cnv)

        is_smaller_than_min_cnv_len, rejection_reason = self.__is_smaller_than_min_cnv_len(cnv)
        cnv.rejection_reason += rejection_reason
        if is_smaller_than_min_cnv_len:
            retry_cnv_cnt = 2
            #continue
            return False, filter_pass

        # Check if the CN is 2 --> yes discard
        is_cn_neutral, rejection_reason = self.__is_cn_is_neutral(cnv=cnv,
                                                                  cn_neutral=self.genome_info['chr_ploidy'][
                                                                      cnv.chromosome])
        cnv.rejection_reason += rejection_reason
        if is_cn_neutral:
            retry_cnv_cnt = 2
            #continue
            return False, filter_pass

        # Check for similarity to surrounding coverage
        filter_pass[
            "cnv_is_too_similar_to_surrounding_coverage"], rejection_reason = self.cnv_is_too_similar_to_surrounding_coverage(
            cnv=cnv, min_cnv_len_filter_factor=0.5)
        filter_pass["cnv_is_too_similar_to_surrounding_coverage"] = not filter_pass[
            "cnv_is_too_similar_to_surrounding_coverage"]
        # filter_pass["cnv_is_different_to_surrounding_coverage"], rejection_reason = \
        #    self.cnv_is_different_to_surrounding_coverage(cnv=cnv, min_cnv_len_filter_factor=0.5)
        cnv.rejection_reason += rejection_reason

        # Check if the CNV is too similar to the surrounding coverage by using a 1 slope filter
        filter_pass["cnv_is_too_similar_to_surrounding_coverage_1slope"], rejection_reason = \
            self.cnv_is_too_similar_to_surrounding_coverage_1slope(cnv=cnv)
        filter_pass["cnv_is_too_similar_to_surrounding_coverage_1slope"] = not filter_pass[
            "cnv_is_too_similar_to_surrounding_coverage_1slope"]
        cnv.rejection_reason += rejection_reason

        # Check if cnv coverage values are within dynamic thresholds
        del_threshold, dup_threshold = self.cnv_metrics.get_del_dup_thresholds(chromosome=cnv.chromosome,
                                                                               strict=True)
        filter_pass["cnv_coverage_values_are_within_dynamic_cnv_len_thresholds"], rejection_reason = (
            self.cnv_coverage_values_are_within_dynamic_cnv_len_thresholds(cnv=cnv,
                                                                           del_threshold=del_threshold,
                                                                           dup_threshold=dup_threshold))
        cnv.rejection_reason += rejection_reason

        noise_is_withing_sample_noise_thresholds, rejection_reason = (
            self.cnv_noise_is_withing_sample_noise_thresholds(cnv=cnv,
                                                              smaller_size_bp=self.small_cnv_size_threshold))
        cnv.rejection_reason += rejection_reason

        filter_pass["cnv_noise_is_withing_sample_noise_thresholds"] = noise_is_withing_sample_noise_thresholds
        if np.nanstd(cnv.cov) <= 0.5:
            filter_pass["cnv_noise_is_withing_sample_noise_thresholds"] = True
            cnv.rejection_reason += f"CNV has a cov SD of {round(np.nanstd(cnv.cov), 3)} <= 0.5; skipping Delta noise detection;"

        passed_b_allelic_frequency, rejection_reason = self.rescue_filter_has_b_allelic_frequency(cnv=cnv)
        cnv.rejection_reason += rejection_reason
        pass
        if passed_b_allelic_frequency:
            filter_pass["rescue_filter_has_b_allelic_frequency"] = True
            # overwrite = True
        else:
            filter_pass["rescue_filter_has_b_allelic_frequency"] = False
        #if noise_is_withing_sample_noise_thresholds:
        #    # filter_pass.append(True)
        #    # TODO: Re-enable the B-AF filter
        #    # If the noise filter is false it indicates a lot of noise --> check if CNV can be rescued
        #    # If the noise filter is true it indicates that the CNV does not have a lot of noise
        #    # if noise_is_withing_sample_noise_thresholds:
        #    # Rescue CNV filter Idea to overwrite CNV pass filters if the CNV is a rescued by the rescue filters
        #    passed_b_allelic_frequency, rejection_reason = self.rescue_filter_has_b_allelic_frequency(cnv=cnv)
        #    cnv.rejection_reason += rejection_reason
        #
        #    pass
        #    # Determine Unidip
        #    #detect_miltimodal = UniDip(cnv.snv_mafs)
        #    #dist_detected = detect_miltimodal.run()
        #    pass
        #    if passed_b_allelic_frequency:
        #        filter_pass["rescue_filter_has_b_allelic_frequency"] = True
        #        # overwrite = True
        #    else:
        #        filter_pass["rescue_filter_has_b_allelic_frequency"] = False
        #else:
        #    # If sd of cov is within 0.5 cnv is not noisy enough to apply the rescue filter
        #    if np.nanstd(cnv.cov) <= 0.5:
        #        filter_pass["cnv_noise_is_withing_sample_noise_thresholds"] = True
        #        cnv.rejection_reason += f"CNV has a cov SD of {round(np.nanstd(cnv.cov),3)} <= 0.5; skipping Delta noise detection;"

        cnv_passed_filters = True
        if False in filter_pass.values():
            cnv_passed_filters = False
        retry_cnv_cnt = 2  # break the loop if all filters passed or if overwrite is True
        #continue
        return cnv_passed_filters, filter_pass

    def apply_filters(self, cnvs) -> list:
        """
        Use the surrounding of a final CNV to determine if the CNV is actually a CNV or not. The Surrounding is used to get a
        reference value. The two reference values (left and right of the CNV) are calculated by the mean of each cov
        values within half the size of the CNV.
        :param cnv: Actual CNV that needs to be verified if it is a true positive or false positive.
        :param coverage: Ploidy normalzied coverage.
        :return:
        """
        result = []
        idx = -1
        insert_idx = 0
        cnvs_len = len(cnvs)
        for cnv in cnvs:
            idx += 1
            retry_cnv_cnt = 0
            cnv_passed_filters = False

            # Checking if index is bigger than 0 -> save previous CNV in tmp_pre_cnv
            self.tmp_pre_cnv = cnvs[idx - 1] if idx > 0 else None
            # Checking if the index is smaller than the cnvs length -> save next CNV in tmp_post_cnv
            self.tmp_post_cnv = cnvs[idx + 1] if idx + 1 < cnvs_len else None
            # Check if the cnv made it to the final filter check
            cnv.rejection_reason += f"Made it to the final filter check;{cnv.cn_status}"

            passed_split_cnvs = []

            cnv_passed_filters, filter_pass = self.cnv_passed_all_filters(cnv)
            if not cnv_passed_filters:
                cnv.rejection_reason += "FAILED final filters;"
                continue  # Didnt pass all filters --> discard CNV

            if len(passed_split_cnvs) > 0:
                for passed_split_cnv in passed_split_cnvs:
                    result.append(passed_split_cnv)
            else:
                # Passed all filters
                cnv.rejection_reason += "PASSED ALL FILTERS;"
                result.append(cnv)
        return result

    def rescue_filter_has_b_allelic_frequency(self, cnv) -> tuple:
        """
        Check if the CNV has a bi-allelic frequency. If yes, return True
        To calculate the AF the ref and alt values from the AD tag are used
        :param cnv: The CNV
        :return: tuple True/False and rejection reason
        """
        rejection_reason = ""
        # Get SNPs in the region of the CNV
        if self.snv_analsyis is None:
            rejection_reason += "NO SNPs provided;"
            return True, rejection_reason
        # checking if the CNV chrom is a ploidy 1 chromosome. If yes skip filter
        #if  self.genome_info['chr_ploidy'][cnv.chromosome] == 1:
        #    rejection_reason += f"Chromosome {cnv.chromosome} is on a ploidy 1 chromosome. Skipping B-AF rescue filter;"
        #    return True, rejection_reason

        self.logger.debug(
            f"bi-allelic frequency rescue filter for CNV {cnv.chromosome}:{cnv.start}-{cnv.end} with GT {cnv.gt}")

        afs = self.snv_analsyis.get_snps_afs_at_cnv_region(cnv=cnv)
        if len(afs) < 10:
            rejection_reason += f"[LOW_SNV] - skipping bi-allelic frequency. Not enough SNPs ({len(afs)}<10);"
            cnv.filter.add("LOW_SNV")
            return True, rejection_reason  # Keep true for smaller then 10 SNVs --> results in Fitler --> low

        # if the maf value is larger than 0.5, we take 1-maf to get the minor allele frequency
        mAFs = [ af if af <= 0.5 else 1 - af for af in afs ]
        #mAFs = afs
        cnv.snv_mafs = mAFs

        cnv_mafs_mean = np.nanmean(mAFs)
        cnv_mafs_median = np.nanmedian(mAFs)
        #self.logger.debug(
        #    f" CNV CN {cnv.cn_status} mAFs: mean {round(np.nanmean(mAFs), 3)}, median {round(np.nanmedian(mAFs), 3)}, std {round(np.nanstd(mAFs), 3)}, min {round(np.nanmin(mAFs), 3)}, max {round(np.nanmax(mAFs), 3)}")
        #return True
        # Determine if the bi-allelic frequency has a multimodal distribution. If yes, we will use the first peak as the
        # target bi-allelic frequency.
        dist_detected = None
        try:
            detect_miltimodal = UniDip(mAFs)
            dist_detected = detect_miltimodal.run()
        except Exception as e:

            self.logger.debug(e)
            cnv.rejection_reason += f"Error detecting multimodal distribution in B-AF --> Falling back to median;"

        if dist_detected is not None and len(dist_detected) > 1:
            # Multimodal distribution detected
            start_idx, end_idx = dist_detected[0]
            cnv_mafs_median = np.nanmedian(detect_miltimodal.dat[start_idx:end_idx])
            rejection_reason += (f"Multimodal distribution detected in B-AF with peaks at {dist_detected[0]} -> "
                                 f"using first peak median {round(cnv_mafs_median,3)};")
            self.logger.debug(
                f" CNV CN {cnv.cn_status} Multimodal distribution detected in B-AF with peaks at {dist_detected[0]} -> "
                f"using first peak median {round(cnv_mafs_median,3)};")
            if len(detect_miltimodal.dat[start_idx:end_idx]) < 10:
                rejection_reason += (f"Rescue filter - skipping bi-allelic frequency. "
                                     f"Not enough SNPs after peak filtering in first peak (<10);")
                return True, rejection_reason

        # Check if it might be LOH --> MAF median would be close 0 [0.0-0.1] with 10% deviation
        if cnv_mafs_median <= 0.1:
            # Check where most of the MAFs are located
            mAFs_hist = np.histogram(mAFs, range=(0.0, 0.5), bins="auto")
            # Get the bin with the highest count
            max_bin_idx = np.argmax(mAFs_hist[0])
            # Get the bin range
            bin_start = mAFs_hist[1][max_bin_idx]
            bin_end = mAFs_hist[1][max_bin_idx + 1]
            # Check if the bin range is within the LOH range
            if bin_end <= 0.1:
                rejection_reason += (f"BAF indicates potential LOH with median MAF {round(cnv_mafs_median,3)} "
                                     f"and histogram peak at {round(bin_start,3)}-{round(bin_end,3)};")
                return True, rejection_reason
        # Check if the AF meets the condition that it is heterozygous. If CN is 0,1,3,5,... it should not be 0.5.
        # If CN is even, DEL/DUP can be symmetric with a low chance, resulting in a potential non rescue.
        target_af = self.snv_analsyis.perfect_het_af
        target_af_deviation = self.snv_analsyis.max_deviation_perfect_het_af

        if cnv_mafs_median <= self.snv_analsyis.perfect_het_af - self.snv_analsyis.max_deviation_perfect_het_af or \
                cnv_mafs_median >= self.snv_analsyis.perfect_het_af + self.snv_analsyis.max_deviation_perfect_het_af:
            # Check if the median MAF is within the expected range of the bi-allelic frequency for the CN
            is_in_cn_window = False
            mAF_targets = []
            mBAF_max_deviation_tmp = self.mBAF_max_deviation
            if f"{cnv.cn_status}" in self.mBAF.keys():
                mAF_targets = self.mBAF[f"{cnv.cn_status}"]
                # Exception for chromosomes with ploidy 1 (e.g. chrY)
                if self.genome_info['chr_ploidy'][cnv.chromosome] == 1:
                    mAF_targets = [0, 1.0]
                    rejection_reason += f"Chromosome {cnv.chromosome} is a ploidy 1 chromosome. Using mBAF targets {mAF_targets};"
                    mBAF_max_deviation_tmp = 0.5-0.12
                # Check if the median MAF is within the expected range of the bi-allelic frequency for the CN
                for mBAF_target in mAF_targets:
                    if mBAF_target - mBAF_max_deviation_tmp <= cnv_mafs_median <= mBAF_target + mBAF_max_deviation_tmp:
                        is_in_cn_window = True
                        break
            else:
                rejection_reason += f"CNV CN{cnv.cn_status} is not in the CN lookup table (CN0-CN{max(self.mBAF.keys())});"
                return True, rejection_reason
            if is_in_cn_window:
                return True, rejection_reason
            else:
                rejection_reason += (f"BAF did not match the expected CNV CN{cnv.cn_status} with the median"
                                         f" {round(cnv_mafs_median,3)} is not in the expected AF range:"
                                         f"{mAF_targets} +/- {mBAF_max_deviation_tmp};")
                # SNVs dont agree with CNV --> only changing FILTER TAG instad of rejecting completely
                cnv.filter.add("BAF_FAIL")
                return True, rejection_reason
                #return False, rejection_reason


        # Otherwise, the CNV is not rescued by the bi-allelic frequency filter
        rejection_reason += (f"B-AF rescue filter did not pass. Median MAF{round(np.nanmedian(mAFs), 3)} "
                                 f"is within {self.snv_analsyis.perfect_het_af}"
                                 f" +/- {self.snv_analsyis.max_deviation_perfect_het_af};")
        cnv.filter.add("BAF_FAIL")
        return True, rejection_reason
        #return False, rejection_reason

    def __get_coverages_at_cnv_position_start_center_end_mean(self, cnv, window_size: float = 0.1):
        """
        Get the coverage values at the start, center and end of the CNV. The start position at cnv (10%),
         center position at cnv (50%), end position at cnv (90%).
        :param cnv: The CNV
        :param window_size: The window size e.g. 10% -> 5% before and after the position
        :return:
        """
        # Get position data length
        cnv_sample_length = len(cnv.cov)
        # Get index of the start, center and end position ... represent the position of the cnv at 10%, 50% and 90%
        cc_start_start_idx, cc_start_end_idx = int(cnv_sample_length * (0.1 - window_size / 2)), int(
            cnv_sample_length * (0.1 + window_size / 2))
        cc_center_start_idx, cc_center_end_idx = int(cnv_sample_length * (0.5 - window_size / 2)), int(
            cnv_sample_length * (0.5 + window_size / 2))
        cc_end_start_idx, cc_end_end_idx = int(cnv_sample_length * (0.9 - window_size / 2)), int(
            cnv_sample_length * (0.9 + window_size / 2))

        # Get the mean of the coverage values at the start, center and end of the CNV
        cov_start = np.nanmean(cnv.cov[cc_start_start_idx:cc_start_end_idx])
        cov_center = np.nanmean(cnv.cov[cc_center_start_idx:cc_center_end_idx])
        cov_end = np.nanmean(cnv.cov[cc_end_start_idx:cc_end_end_idx])

        return cov_start, cov_center, cov_end

    def __get_coverage_at_position_window(self, chromosome, position, window_size):
        """
        Get the coverage values at a specific position and a window size.
        :param chromosome: The chromosome
        :param position: The position
        :param window_size: The window size
        :return:
        """
        # Get the index of the position
        idx = self.get_index_from_position_data(chromosome, position)
        start_idx = idx - window_size
        end_idx = idx + window_size
        return self.coverage_analysis[chromosome]['cov_data'].normalized_cov_ploidy[start_idx:end_idx]

    def __add_pre_cnv_coverage(self, cnv, distance):
        """
        Add the coverage values before the CNV to the CNV. The coverage values are not allowed to contain blacklisted
        regions.
        :param cnv: The CNV
        :param distance: The distance to the CNV
        :return:
        """
        # Is distance within a blacklisted region? If yes, get the end position of the blacklisted region and check if
        # the end of the blacklist if before the start of the CNV. If yes return the coverage values of the
        # blacklist end position to the start of the cnv. If the distance is not overlapping with any blacklist region
        # return the coverage values of the distance to the start of the CNV.
        safety_margin = 5000
        new_start_position = cnv.start - distance - safety_margin
        if new_start_position < 0:
            new_start_position = 0
        # Checking if the new starting position is smaller than the tmp_pre_cnv end position. If yes, set the new
        # starting position to the end of the tmp_pre_cnv
        if self.tmp_pre_cnv is not None:
            if new_start_position < self.tmp_pre_cnv.end:
                new_start_position = self.tmp_pre_cnv.end
        # Check if the new start position is within a blacklisted region
        blacklist_object = self.__position_is_within_a_blacklisted_region(cnv.chromosome, new_start_position)

        # If not None, an overlapping blacklist region was found
        if blacklist_object is not None:
            # Calculate the new start position
            new_start_position = blacklist_object[1]

        # Get the coverage values from the new start position to the start of the CNV
        start_idx = self.get_index_from_position_data(cnv.chromosome, new_start_position)
        end_idx = self.get_index_from_position_data(cnv.chromosome, cnv.start - safety_margin)
        return self.coverage_analysis[cnv.chromosome]['cov_data'].normalized_cov_ploidy[start_idx:end_idx]

    def __add_pre_cnv_coverage_window_size(self, cnv, distance_p: float = 0.1, window_size: float = 0.1) -> tuple:
        """
        Add the coverage values before the CNV to the CNV. The coverage values are not allowed to contain blacklisted
        regions.
        :param cnv: The CNV
        :param distance_p: The distance to the CNV in percent of the CNV size. A cap of 1MB is introduced. Keeping only
        the smaller value of distance_p or 1MB. This avoids using approximate values which might be still affected by
        by the cnv region itself.
        :param window_size: The window size in percentage. E.g. 0.1 = 10%
        :return:
        """
        rejection_reason = ""
        # Is distance within a blacklisted region? If yes, get the end position of the blacklisted region and check if
        # the end of the blacklist if before the start of the CNV. If yes return the coverage values of the
        # blacklist end position to the start of the cnv. If the distance is not overlapping with any blacklist region
        # return the coverage values of the distance to the start of the CNV.

        # Calculating the new starting position and round to the nearest bin size for the pre coverage window
        new_start_position_start = cnv.start - int(cnv.size * (distance_p + window_size / 2))
        new_start_position_start = int(new_start_position_start - (new_start_position_start % self.bin_size))
        new_start_position_end = cnv.start - int(cnv.size * (distance_p - window_size / 2))
        new_start_position_end = int(new_start_position_end - (new_start_position_end % self.bin_size))

        """
        |--- pre cnv region ---| ... |--- cnv region ---| ... |--- post cnv region ---|
        Checking if the new_start_position_start and new_start_position_end is overlapping with the region of the
        tmp_pre_cnv. If the new_start_position_end is bigger than the end of the tmp_pre_cnv, check if the new_start_position_start
        is smaller than the end of the tmp_pre_cnv. If yes, set the new_start_position_start to the end of the tmp_pre_cnv.
        Otherwise, return None
        """
        if self.tmp_pre_cnv is not None:
            if new_start_position_end > self.tmp_pre_cnv.end:
                # Pre region can still start before the tmp_pre_cnv
                # Checking if the new start position is smaller than the end of the tmp_pre_cnv
                if new_start_position_start < self.tmp_pre_cnv.end:
                    new_start_position_start = self.tmp_pre_cnv.end
                else:
                    if self.as_dev:
                        rejection_reason += "Skipping pre region - fully overlapping with previous CNV;"
                    return None, rejection_reason
            else:
                return None, rejection_reason

        # Apply a cap of 1MB
        if cnv.start - new_start_position_start > 1000000:
            new_start_position_start = cnv.start - 1000000

        if new_start_position_start < 0:
            new_start_position_start = 0
        # Check if the new start position is within a blacklisted region
        blacklist_object = self.__position_range_is_within_a_blacklisted_region(cnv.chromosome,
                                                                                new_start_position_start,
                                                                                new_start_position_end)

        # If not None, an overlapping blacklist region was found
        if blacklist_object is not None:
            # Calculate the new start position
            new_start_position_start = int(blacklist_object[1])
            # if new start start is bigger than new start end --> the pre coverage window is fully covered by a blacklist
            if new_start_position_start >= new_start_position_end:
                return None, rejection_reason

        # Get the coverage values from the new start position to the start of the CNV
        start_idx = self.get_index_from_position_data(cnv.chromosome, new_start_position_start)
        end_idx = self.get_index_from_position_data(cnv.chromosome, new_start_position_end)
        return self.coverage_analysis[cnv.chromosome]['cov_data'].normalized_cov_ploidy[start_idx:end_idx], rejection_reason

    def __add_post_cnv_coverage_window_size(self, cnv, distance_p: float = 0.1, window_size: float = 0.1):
        """
        Add the coverage values after the CNV to the CNV. The coverage values are not allowed to contain blacklisted
        regions.
        :param cnv: The CNV
        :param distance_p: The distance to the CNV in percent of the CNV size. A cap of 1MB is introduced. Keeping only
        the smaller value of distance_p or 1MB.
        :param window_size: The window size in percentage. E.g. 0.1 = 10%
        :return:
        """
        rejection_reason = ""
        # Is distance within a blacklisted region? If yes, get the end position of the blacklisted region and check if
        # the end of the blacklist if before the start of the CNV. If yes return the coverage values of the
        # blacklist end position to the start of the cnv. If the distance is not overlapping with any blacklist region
        # return the coverage values of the distance to the start of the CNV.

        # Calculating the new starting position and round to the nearest bin size
        new_end_position_start = cnv.end + int(cnv.size * (distance_p - window_size / 2))
        new_end_position_start = int(new_end_position_start - (new_end_position_start % self.bin_size))
        new_end_position_end = cnv.end + int(cnv.size * (distance_p + window_size / 2))
        new_end_position_end = int(new_end_position_end - (new_end_position_end % self.bin_size))

        """
        |--- pre cnv region ---| ... |--- cnv region ---| ... |--- post cnv region ---|       
        Checking if the new_end_position_start and new_end_position_end is overlapping with the region of the
        tmp_post_cnv. If the new_end_position_start is smaller than the start of the tmp_post_cnv, check if the new_end_position_end
        is bigger than the start of the tmp_post_cnv. If yes, set the new_end_position_end to the start of the tmp_post_cnv.
        Otherwise, return None
        """
        if self.tmp_post_cnv is not None:
            if new_end_position_start < self.tmp_post_cnv.start:
                # Post region can still end after the tmp_post_cnv start
                # Checking if the new end position is bigger than the start of the tmp_post_cnv
                if new_end_position_end > self.tmp_post_cnv.start:
                    new_end_position_end = self.tmp_post_cnv.start
                else:
                    if self.as_dev:
                        rejection_reason += "Skipping post region - fully overlapping with next CNV;"
                    return None, rejection_reason

        if new_end_position_end > self.coverage_analysis[cnv.chromosome]['cov_data'].positions.max():
            # set the new end position to the max position rounded to the nearest bin size
            new_end_position_end = (self.coverage_analysis[cnv.chromosome]['cov_data'].positions.max()
                                    - (self.coverage_analysis[cnv.chromosome][
                                           'cov_data'].positions.max() % self.bin_size))

        # Check if the new start position is within a blacklisted region
        blacklist_object = self.__position_range_is_within_a_blacklisted_region(cnv.chromosome, new_end_position_start,
                                                                                new_end_position_end)

        # If not None, an overlapping blacklist region was found
        if blacklist_object is not None:
            # Calculate the new start position
            new_end_position_end = int(blacklist_object[0])
            # If new end end is smaller than new end start --> the post coverage window is fully covered by a blacklist
            if new_end_position_end <= new_end_position_start:
                return None, rejection_reason

        # Get the coverage values from the new start position to the start of the CNV
        start_idx = self.get_index_from_position_data(cnv.chromosome, new_end_position_start)
        end_idx = self.get_index_from_position_data(cnv.chromosome, new_end_position_end)
        return self.coverage_analysis[cnv.chromosome]['cov_data'].normalized_cov_ploidy[start_idx:end_idx], rejection_reason

    def get_index_from_position_data(self, chromosome: str, position: int):
        """
        Get the index of the start and end position from the coverage data.
        :param position:
        :param chromosome: The chromosome
        :return:
        """

        position = int(position)
        # Get index of position in the coverage data position
        positions = np.array(self.coverage_analysis[chromosome]['cov_data'].positions)
        idx = np.where(positions == position)[0]
        if len(idx) == 0:
            idx = np.where(positions > position)[0]
            # if position is bigger than the max position, return the last index
            if position > positions.max():
                idx = [len(positions) - 1]
        # check is idx is empty
        #if len(idx) == 0:
        #    return None
        return idx[0]

    def __add_post_cnv_coverage(self, cnv, distance):
        """
        Add the coverage values after the CNV to the CNV. The coverage values are not allowed to contain blacklisted
        regions.
        :param cnv: The CNV
        :param distance: The distance to the CNV
        :return:
        """
        # Is distance within a blacklisted region? If yes, get the end position of the blacklisted region and check if
        # the end of the blacklist if before the start of the CNV. If yes return the coverage values of the
        # blacklist end position to the start of the cnv. If the distance is not overlapping with any blacklist region
        # return the coverage values of the distance to the start of the CNV.
        safety_margin = 5000
        corrected_distance = int(distance + self.bin_size - (distance % self.bin_size))
        new_end_position = int(cnv.end + corrected_distance + safety_margin)
        # Checking if the new end position is bigger than the tmp_post_cnv start position. If yes, set the new
        # end position to the start of the tmp_post_cnv
        if self.tmp_post_cnv is not None:
            if new_end_position > self.tmp_post_cnv.start:
                new_end_position = self.tmp_post_cnv.start

        if new_end_position > self.coverage_analysis[cnv.chromosome]['cov_data'].positions.max():
            # set the new end position to the max position rounded to the nearest bin size
            new_end_position = (self.coverage_analysis[cnv.chromosome]['cov_data'].positions.max()
                                - (self.coverage_analysis[cnv.chromosome]['cov_data'].positions.max() % self.bin_size))

        # Check if the new start position is within a blacklisted region
        blacklist_object = self.__position_is_within_a_blacklisted_region(cnv.chromosome, new_end_position)

        # If not None, an overlapping blacklist region was found
        if blacklist_object is not None:
            # Calculate the new start position
            new_end_position = blacklist_object[0]

        # Get the coverage values from the new start position to the start of the CNV
        start_idx = self.get_index_from_position_data(cnv.chromosome, cnv.end+safety_margin)
        end_idx = self.get_index_from_position_data(cnv.chromosome, int(new_end_position))
        return self.coverage_analysis[cnv.chromosome]['cov_data'].normalized_cov_ploidy[start_idx:end_idx]

    def __position_is_within_a_blacklisted_region(self, chromosome: str, position: int):
        """
        Check if a position is within a blacklisted region.
        :param position: The position
        :return:
        """
        for blacklist in self.blacklist[chromosome]:
            if int(blacklist[0]) <= int(position) <= int(blacklist[1]):
                return blacklist
        return None

    def __position_range_is_within_a_blacklisted_region(self, chromosome: str, start: int, end: int):
        """
        Check if a position is within a blacklisted region.
        :param position: The position
        :return:
        """
        for blacklist in self.blacklist[chromosome]:
            if int(blacklist[0]) <= int(start) <= int(blacklist[1]) or int(blacklist[0]) <= int(end) <= int(
                    blacklist[1]):
                return blacklist
        return None

    def __get_stats(self, coverage):
        """
        Get the mean and standard deviation of the coverage values.
        :param coverage: The coverage values
        :return:
        """
        mean = np.nanmean(coverage)
        std = np.nanstd(coverage)
        return mean, std

    def __get_min_cov_len(self, filter_factor=0.5):
        cnv_size_offset = max(self.min_value_positions, int(self.min_cnv_len * filter_factor))
        return cnv_size_offset * 0.5 / self.bin_size

    def cnv_is_too_similar_to_surrounding_coverage_1slope(self, cnv) -> tuple:
        """
        Determines if the CNV is different from the surrounding coverage values.
        There are 3 coverage samples taken from the CNV:
        - The first coverage value is taken 10% of the CNV size within the CNV (cc_start)
        - The second coverage value is taken 50% of the CNV size within the CNV (cc_center)
        - The third coverage value is taken 90% of the CNV size within the CNV (cc_end)
        The surrounding coverage values are located min_cnv_len * min_cnv_len_filter_factor before and after the CNV.
        For each region the slope/gradient is evaluated

        :param cnv:
        :param min_cnv_len_filter_factor:
        :return:
        """
        rejection_reason = ""
        # Get the coverage values at the start (10%), center(50%) and end(90%) of the CNV.
        cnv_cov_start_mean, cnv_cov_center_mean, cnv_cov_end_mean = self.__get_coverages_at_cnv_position_start_center_end_mean(
            cnv, window_size=0.1)  # vars = x, y, z
        x, y, z = cnv_cov_start_mean, cnv_cov_center_mean, cnv_cov_end_mean

        # Get the coverage values before and after the CNV
        pre_cnv_cov, rr_pre = self.__add_pre_cnv_coverage_window_size(cnv=cnv, distance_p=0.1, window_size=0.1)  # var = a
        post_cnv_cov, rr_pos = self.__add_post_cnv_coverage_window_size(cnv=cnv, distance_p=0.1, window_size=0.1)  # var = b
        rejection_reason += rr_pre + rr_pos
        # Checking if pre_cnv_cov has enough coverage values

        coverage_delta = 0.1
        region_slack = 0.1 # Allows a surrounding coverage region to be off by 0.1 compared to the CNV corner regions
        pre_cov_available = True
        post_cov_available = True
        if pre_cnv_cov is None:
            if self.as_dev:
                rejection_reason += 'Pre coverage was fully covered by blacklisted region;'
            pre_cov_available = False
        else:
            if len(pre_cnv_cov) < self.min_cov_len:
                if self.as_dev:
                    rejection_reason += 'Too few coverage values in pre region unable to determine the slope;'
                pre_cov_available = False
        if post_cnv_cov is None:
            if self.as_dev:
                rejection_reason += 'Post coverage was fully covered by blacklisted region;'
            post_cov_available = False
        else:
            if len(post_cnv_cov) < self.min_cov_len:
                if self.as_dev:
                    rejection_reason += 'Too few coverage values in post region unable to determine the slope;'
                post_cov_available = False
        if not pre_cov_available or not post_cov_available:
            return False, rejection_reason

        a, b = np.nanmean(pre_cnv_cov), np.nanmean(post_cnv_cov)
        calc_delta = -1
        # For DELs
        ## If a <= b --> positive slope and if b < a --> negative slope
        if cnv.type == "DEL":
            # check if a > x and b > z # Pre and post coverage should be bigger than the CNV coverage
            if a <= x - region_slack:
                rejection_reason += f"Pre coverage is smaller than the CNV coverage start: {round(a, 3)} <= {round(x, 3)};"
                return True, rejection_reason
            if b <= z - region_slack:
                rejection_reason += f"Post coverage is smaller than the CNV coverage end: {round(b, 3)} <= {round(z, 3)};"
                return True, rejection_reason
            # Slope checking
            if a <= b:
                calc_delta = a - z
                # positive slope ... the coverage is increasing over the span of the CNV
                if x <= y <= z:
                    #return False
                    # Checking if z is similar to a. If not return False ... z is bigger than
                    #if z >= a:
                    if z - a > -coverage_delta:
                        rejection_reason += f"Positive slope: {round(x, 3)} <= {round(y, 3)} <= {round(z, 3)};"
                        rejection_reason += f"Pre coverage is smaller than the CNV coverage end: {round(a, 3)} <= {round(x, 3)};"
                        return True, rejection_reason

            elif b < a:
                # negative slope ... the coverage is decreasing over the span of the CNV
                calc_delta = b - x
                if x >= y >= z:
                    #return False
                    # Check if x is similar to b. If not return False ... x is smaller than
                    #if x <= b:
                    if x - b > -coverage_delta:
                        rejection_reason += f"Negative slope: {round(x, 3)} >= {round(y, 3)} >= {round(z, 3)};"
                        rejection_reason += f"Post coverage is bigger than the CNV coverage start: {round(b, 3)} <= {round(x, 3)};"
                        return True, rejection_reason

        # For DUPs
        ## If a >= b --> positive slope and if b > a --> negative slope
        elif cnv.type == "DUP":
            # check if a < x and b < z # Pre and post coverage should be smaller than the CNV coverage
            if a >= x + region_slack:
                rejection_reason += f"Pre coverage is bigger than the CNV coverage start: {round(a, 3)} >= {round(x, 3)};"
                return True, rejection_reason
            if b >= z + region_slack:
                rejection_reason += f"Post coverage is bigger than the CNV coverage end: {round(b, 3)} >= {round(z, 3)};"
                return True, rejection_reason
            # Slope checking
            if a < b:
                # positive slope ... the coverage is increasing over the span of the CNV
                calc_delta = a - z
                if x >= y >= z:
                    #return False
                    # Checking if z is similar to a. If not return False ... z is smaller than
                    #if z <= a:
                    if a - z > -coverage_delta:
                        rejection_reason += f"Positive slope: {round(x, 3)} >= {round(y, 3)} >= {round(z, 3)};"
                        rejection_reason += f"Pre coverage is bigger than the CNV coverage end: {round(a, 3)} >= {round(x, 3)};"
                        return True, rejection_reason

            elif b <= a:
                # negative slope ... the coverage is decreasing over the span of the CNV
                calc_delta = b - x
                if x <= y <= z:
                    #return False
                    # Check if x is similar to b. If not return False ... x is bigger than
                    #if x >= b:
                    if b - x > -coverage_delta:
                        rejection_reason += f"Negative slope: {round(x, 3)} <= {round(y, 3)} <= {round(z, 3)};"
                        rejection_reason += f"Post coverage is smaller than the CNV coverage start: {round(b, 3)} >= {round(x, 3)};"
                        return True, rejection_reason
            else:
                pass
        pass
        rejection_reason += f"Passed all slope checks;"
        rejection_reason += f"DEBUG-calc_delta:{round(calc_delta, 5)}"

        return False, rejection_reason

    def cnv_is_too_similar_to_surrounding_coverage(self, cnv, min_cnv_len_filter_factor=0.5) -> tuple:
        """
        Determines if the CNV is different from the surrounding coverage values. The surrounding coverage values are
        located min_cnv_len * min_cnv_len_filter_factor before and after the CNV. If a region contains a blacklisted
        region, the surrounding coverage is trimmed to the closest location to the CNV start or end.
        :param min_cnv_len_filter_factor:
        :param cnv: The actual CNV
        :return: False: CNV is different compared to the surrounding coverage values. True: CNV is too similar to the
        surrounding coverage values.
        """
        is_similar_to_surrounding_coverage = False
        is_similar_to_pre_coverage = False
        is_similar_to_post_coverage = False

        cnv_size_offset = max(self.min_value_positions, int(self.min_cnv_len * min_cnv_len_filter_factor))

        # Get pre CNV coverage
        pre_cnv_cov = self.__add_pre_cnv_coverage(cnv, cnv_size_offset)
        post_cnv_cov = self.__add_post_cnv_coverage(cnv, cnv_size_offset)

        # Get the stats of the coverage values (pre, post and cnv)
        pre_cnv_mean, pre_cnv_std = self.__get_stats(pre_cnv_cov)
        pre_cnv_std = min(0.5, pre_cnv_std)
        post_cnv_mean, post_cnv_std = self.__get_stats(post_cnv_cov)
        post_cnv_std = min(0.5, post_cnv_std)
        cnv_mean, cnv_std = self.__get_stats(cnv.cov)

        # Disable pre or post surrounding if it has less then 50% of the min_cnv_len of value. If min_cnv_len is 100000
        # and min_cnv_len_filter_factor is 0.5, then the pre and post surrounding should have at least 25000 values.
        # Nan values are not counted.

        # Get of not nan values
        min_cov_len = cnv_size_offset * 0.5 / self.bin_size  # ToDo move to static variable  ... No need to recalc this
        pre_has_sufficient_values = np.count_nonzero(~np.isnan(pre_cnv_cov)) >= min_cov_len
        post_has_sufficient_values = np.count_nonzero(~np.isnan(post_cnv_cov)) >= min_cov_len

        # Check if the CNV coverage is different from the surrounding coverage. This is true when the CNV coverage mean
        # is within the standard deviation of the surrounding coverage.
        pre_cnv_std_factor = pre_cnv_std * self.sd_similarity_factor
        post_cnv_std_factor = post_cnv_std * self.sd_similarity_factor

        rejection_reason = ""
        offset = 0.1  # used to make the comparison if the cnv is similar or not
        # if to few values are present in the pre or post surrounding, disable the filter
        if pre_has_sufficient_values:
            # Check if the CNV coverage is different from the pre coverage
            if pre_cnv_mean - pre_cnv_std_factor + offset < cnv_mean < pre_cnv_mean + pre_cnv_std_factor - offset:
                is_similar_to_pre_coverage = True
                if self.as_dev:
                    rejection_reason += f'Too similar to pre coverage mean={round(pre_cnv_mean, 3)},sd*{self.sd_similarity_factor}={round(pre_cnv_std_factor, 3)},actual_mean={round(cnv_mean, 3)};'
        else:
            if self.as_dev:
                rejection_reason += f'Pre coverage has too few values;'

        if post_has_sufficient_values:
            # Check if the CNV coverage is different from the post coverage
            if post_cnv_mean - post_cnv_std_factor + offset < cnv_mean < post_cnv_mean + post_cnv_std_factor - offset:
                is_similar_to_post_coverage = True
                if self.as_dev:
                    rejection_reason += f'Too similar to post coverage:mean={round(post_cnv_mean, 3)},sd*{self.sd_similarity_factor}={round(post_cnv_std_factor, 3)},actual_mean={round(cnv_mean, 3)};'
        else:
            if self.as_dev:
                rejection_reason += f'Post coverage has too few values;'

        # Check if post and pre coverage has sufficient values if not filter can not be applied
        if not pre_has_sufficient_values and not post_has_sufficient_values:
            is_similar_to_surrounding_coverage = False
            if self.as_dev:
                rejection_reason += f'Pre and post coverage has too few values - Filter not applied;'
            return is_similar_to_surrounding_coverage, rejection_reason

        # If one of the is_similar_to_pre_coverage or is_similar_to_post_coverage is True, it is counted as similar to
        # the surrounding coverage.
        if is_similar_to_pre_coverage or is_similar_to_post_coverage:
            is_similar_to_surrounding_coverage = True
            rejection_reason += 'CNV is too similar to surrounding coverage;'

        #is_different = not is_similar_to_surrounding_coverage

        return is_similar_to_surrounding_coverage, rejection_reason

    def cnv_coverage_values_are_within_dynamic_cnv_len_thresholds(self, cnv, del_threshold, dup_threshold) -> tuple:
        """
        This filter checks if the a certain number of coverage values from the CNV are within a threshold. The threshold
        is calculated by using the size of the individual CNV. A certain amount_percent of coverage values within the CNV must be
        within the threshold. If the CNV is smaller than the minimum CNV length, the CNV is rejected.
        :param cnv:
        :return:
        """
        rejection_reason = ""
        # Get conditional threshold
        #if cnv.size <= 50000:
        #    percentage_value = (55 / (1 + (cnv.size / 50000) ** 2) + 30) / 100
        #else:
        #    percentage_value = (5 * np.exp(-(cnv.size - 500000) / 400000) + 40) / 100

        if cnv.size <= 50000:
            percentage_value = (55 / (1 + (cnv.size / 50000) ** 2) + 30) / 100
        else:
            # elif 50000 < cnv_size < 100000:
            if cnv.size < 100000:
                percentage_value = (5 * np.exp(-(cnv.size - 600000) / 400000) + 30) / 100
            else:
                percentage_value = ((5 * np.exp(-(cnv.size - 175000) / 100000) + 30) / 100) + 0.065
                #percentage_value = percentage_value + 0.065

        # count the number of values that are outside of del and dup thresholds
        del_outside = np.count_nonzero(np.array(cnv.cov) < del_threshold)
        dup_outside = np.count_nonzero(np.array(cnv.cov) > dup_threshold)
        n_outside_ci = del_outside + dup_outside

        # check if more than 50% of the values are outside the confidence interval
        cov_percentage_cnv = int(len(cnv.cov) * percentage_value)

        has_more_values_outside_of_normal_cov_space = n_outside_ci >= cov_percentage_cnv

        if self.as_dev and not has_more_values_outside_of_normal_cov_space:
            rejection_reason += f"Dynamic coverage threshold not met; Only {n_outside_ci} values are under threshold (reqired={round(cov_percentage_cnv, 3)});"

        # if candidate coverage mean is outside the thresholds, keep it
        # if not (del_threshold <= coverage_mean <= dup_threshold) and has_more_values_outside_of_normal_cov_space:
        if has_more_values_outside_of_normal_cov_space:
            return True, rejection_reason

        # Failsafe everything here does not qualify and returns False
        return False, rejection_reason

    def cnv_has_similar_noise_deltas_to_sample_deltas(self, cnv):
        """
        If the CNV has a similar noise delta distribution compared to the sample, it is kept.
        """
        result = False
        min_cnv_size = 1000000  # 1MB are considered for noise
        if cnv.size < min_cnv_size:
            return True

        # Get every 10th coverage value of the CNV
        cnv_sample_cov = cnv.cov[::10]
        # calculate the difference between the coverage values
        cnv_sample_cov_diff = np.diff(cnv_sample_cov)

        # Get the coverage values of the sample
        sample_cov_mean = np.nanmean(cnv_sample_cov_diff)
        sample_cov_std = np.nanstd(cnv_sample_cov_diff)
        sample_cov_med = np.nanmedian(cnv_sample_cov_diff)

        # Check if the sample coverage deltas SD is lower than the noise SD of the whole genome (100 1MB random bins)
        if sample_cov_std <= self.cnv_metrics.coverage_noise_data["sd_delta_diff_q5"]:
            result = True
        else:
            if self.as_dev:
                cnv.rejection_reason += (f"Sample coverage delta SD {round(sample_cov_std, 3)} > "
                                         f"{round(self.cnv_metrics.coverage_noise_data['sd_delta_diff_q5'], 3)};")
        return result

    def cnv_noise_is_withing_sample_noise_thresholds(self, cnv, smaller_size_bp: int = 100000)->tuple:
        """
        Check if the CNV is within the noise distribution of the sample. The CNV is kept if it is within the noise
        distribution.
        :param cnv: CNV candidate
        :param smaller_size_bp: Cutoff size for the CNV. If the CNV size is bigger it is kept automatically.
        """
        result = False
        rejection_reason = ""
        if cnv.size >= smaller_size_bp:
            return True, rejection_reason

        # TODO: Test if offset can work for quantiles by 0.01 for 49% - 0.01 and 51% + 0.01
        #offset = 0.01
        offset = 0.01

        # Check if the coverage delta median is within the noise distribution (49% and 51% quantile)
        cnv_cov_delta_median = np.nanmedian(np.diff(cnv.cov))
        if self.cnv_metrics.coverage_noise_data["quantile_49"] - offset < cnv_cov_delta_median < \
                self.cnv_metrics.coverage_noise_data["quantile_51"] + offset:
            result = True, rejection_reason
        else:
            rejection_reason += (f"Noise CNV delta cov med is outside of the noise distribution values:"
                                     f"median:{round(cnv_cov_delta_median, 3)},mean:{round(np.nanmean(np.diff(cnv.cov)),3)},"
                                     f"noise_quantile_49:{round(self.cnv_metrics.coverage_noise_data['quantile_49'],3)},"
                                     f"noise_quantile_51:{round(self.cnv_metrics.coverage_noise_data['quantile_51'],3)};")
        return result, rejection_reason

    def __is_smaller_than_min_cnv_len(self, cnv)-> tuple:
        """
        Check if the CNV is smaller than the minimum CNV length.
        :param cnv: The CNV
        :return:
        """
        rejection_reason = ""
        if cnv.size < self.min_cnv_len:
            if self.as_dev:
                rejection_reason += (f"CNV size < min cnv len:{cnv.size}<{self.min_cnv_len};")
            return True, rejection_reason
        return False, rejection_reason

    def __is_cn_is_neutral(self, cnv, cn_neutral:int=2)-> tuple:
        """
        Checks if the CNV is declared as CN neutral
        """
        rejection_reason = ""
        #if cnv.cn_status == cn_neutral:
        if round(cnv.median_cov_norm,0) == cn_neutral:
            if self.as_dev:
                rejection_reason += f"CNV is CN neutral: {cnv.cn_status} == {cn_neutral};"
            return True, rejection_reason
        return False, rejection_reason
