import numpy as np
import pandas as pd
from spectre.classes.cnv_candidate import CNVCandidate
from spectre.util import logger
from spectre.analysis.coverage_stats import CoverageData


class CNVCall(object):
    def __init__(self, as_dev=False):
        self.as_dev = as_dev
        self.logger = logger.setup_log(__name__, self.as_dev)
        self.candidate_list = []
        self.min_run = 10  # default = 10; minimum number of bins to be considered a CNV

    def append_candidate(self, sample_origin, bin_size, chromosome_name, cnv_pos_cand_list, cnv_cov_cand_list,
                         current_cnv_type):
        if len(cnv_pos_cand_list) >= self.min_run:
            cnv_candidates = CNVCandidate(sample_origin=sample_origin, bin_size=bin_size)
            cnv_candidates.push_candidates(chromosome_name, cnv_pos_cand_list, cnv_cov_cand_list, current_cnv_type)
            self.candidate_list.append(cnv_candidates)

    def cnv_coverage(self, chromosome_coverage_data: CoverageData, bin_size: float, chromosome_name: str,
                     sample_origin: str="", lower_bound: float = 1.0, upper_bound: float = 3.0):
        # get chromosome_coverage_data ("self.genome_analysis"), for each chromosome, "cov_data:
        # * .position: list size n
        #   .coverage_raw = np.nan
        #   .positions = np.nan
        #   .coverage_log2 = np.nan         # log2(x)
        #   .normalized_cov = np.nan        # x/median
        # * .normalized_cov_ploidy = np.nan   # x/median * 2 -> for diploid
        self.candidate_list = []
        # local
        run = 0
        cnv_pos_cand_list = []
        cnv_cov_cand_list = []
        # cnv_raw_cov_cand_list = []
        run_current_pos = 0
        run_start = 0
        cnv_type = ""
        current_cnv_type = ""
        # lower_bound, upper_bound = 1.5, 2.5  # values outside the CN2
        if not isinstance(chromosome_coverage_data.normalized_cov_ploidy, np.ndarray) or \
                not isinstance(chromosome_coverage_data.positions, np.ndarray):
            self.logger.debug(type(chromosome_coverage_data.normalized_cov_ploidy))
            self.logger.debug(type(chromosome_coverage_data.positions))
            self.logger.warning(f'No data is available, check that the mosdepth.region.bed.gz file is not empty '
                              f'or that the selected chromosome (--only-chr <CHR>) exists')

        k=6
        cov_change_threshold = 0.3 #0.75
        cov_rolling_median_diff = pd.DataFrame(chromosome_coverage_data.normalized_cov_ploidy).rolling(k).median().diff(5).abs().shift(-int(k/2))
        # k=10
        # cov_change_threshold = 0.3 #0.75
        # cov_rolling_median_diff = pd.DataFrame(chromosome_coverage_data.normalized_cov_ploidy).rolling(k).median().diff(5).abs().shift(-int(k/2))
        # cov_rolling_median_diff_now = pd.DataFrame(chromosome_coverage_data.normalized_cov_ploidy).rolling(k).median().diff(5).abs()
        # #cov_rolling_median_diff_new = (cov_rolling_median_diff - cov_rolling_median_diff_now).abs().shift(-int(k/2)).fillna(0)
        # cov_rolling_median_diff_new = (cov_rolling_median_diff - cov_rolling_median_diff_now).abs().fillna(0)
        # # nan values to 0
        # cov_rolling_median_diff = cov_rolling_median_diff.fillna(0)

        #
        cov_at_cov_change = 0
        is_building_a_cnv_candidate = False
        idx = 0
        #for (cov, pos, raw_cov, cov_change) in zip(chromosome_coverage_data.normalized_cov_ploidy,
        #                               chromosome_coverage_data.positions, chromosome_coverage_data.coverage_raw, cov_rolling_median_diff_new[0]):
        for (cov, pos, raw_cov, cov_change) in zip(chromosome_coverage_data.normalized_cov_ploidy,
                                                   chromosome_coverage_data.positions,
                                                   chromosome_coverage_data.coverage_raw,
                                                   cov_rolling_median_diff[0]):
            # start/continue run
            if not np.isnan(cov):
                # #TODO If still in CNV call ... (maybe higher then DEL/DUP thresholds) keep adding values until
                # #  1) coverage under DEL/DEL Threshold
                # #  2) next rising flank of cov_change comes (maybe higher then cov_change_threshold) --> to avoid breaking runs due to noise
                # # FIXME:
                # #  1) Check if the last 5 items of the array are different then the next 5 items in the cov array --> if they are different then we can break the run, if not we can continue the run even if the cov change is higher then the threshold
                #
                # # If the cov_change is under the threshold it signals that there is nothing going one and can continue
                # # to add to the current region.
                # no_cov_change = cov_change < cov_change_threshold
                #
                # if is_building_a_cnv_candidate:
                #     pass
                # # if not no_cov_change --> coverage is changing dramatically
                # # need to check if we are in a CNV call and if the coverage is still above/below the DEL/DUP threshold to continue the run or break it
                # if not no_cov_change and run_start != 0: # and len(cnv_cov_cand_list) > 0:
                #     region_median_cov = np.nanmedian(cnv_cov_cand_list)
                #     # checking if the cov change is not higher then
                #
                #     # Coverage is changing dramatically, calculate the current coverage value is in a DUP: higher, DEL lower as the first region coverage value.
                #     if current_cnv_type == "DUP" and cov > cnv_cov_cand_list[0] and cov > upper_bound and region_median_cov - 0.5 < cov < region_median_cov + 0.5:
                #         no_cov_change = True
                #     elif current_cnv_type == "DEL" and cov < cnv_cov_cand_list[0] and cov < lower_bound and region_median_cov - 0.5 < cov < region_median_cov + 0.5:
                #         no_cov_change = True
                #
                # # Local change
                # significant_local_change = False
                # # checking if there are 5 more values before and after the current position and if the change is higher then the threshold
                # if len(cnv_cov_cand_list) > 5 and len(chromosome_coverage_data.normalized_cov_ploidy[idx:]) > 5:
                #     # get median of the current region (last 5 values) and the next 5 values
                #     last_cov_median = np.nanmedian(cnv_cov_cand_list[-5:])
                #     next_cov_median = np.nanmedian(chromosome_coverage_data.normalized_cov_ploidy[idx:idx+5])
                #     median_diff = abs(next_cov_median - last_cov_median)
                #     if median_diff > cov_change_threshold:
                #         significant_local_change = True
                # # TODO Checking if overwrite when low cov_change and significant_local_change --> indicating that something is rising or falling
                # has_a_rising_falling_flank = False
                # # If a rising or falling flank is detected, we know there is a shift in coverage.
                # # If then the cov_change is low, a new run should be started, if the cov_change is high, the run should be continued to avoid breaking runs due to noise.
                # if significant_local_change and cov_change < cov_change_threshold:
                #     has_a_rising_falling_flank = True
                #     no_cov_change = True
                #
                # # FIXME: Why is the rising flak not detected --> maybe  significant_local_change is assuming there is too much change and suggests a break
                #
                # # Determine CNV Type
                # if (cov > upper_bound or cov < lower_bound) and no_cov_change:
                #if (cov > upper_bound or cov < lower_bound) and no_cov_change and not significant_local_change:
                #if (cov > upper_bound or cov < lower_bound) and no_cov_change and not significant_local_change and not has_a_rising_falling_flank:
                if (cov > upper_bound or cov < lower_bound) and cov_change < cov_change_threshold:
                    cnv_type = "DUP" if cov > upper_bound else "DEL"
                    is_building_a_cnv_candidate = True
                    # start run
                    if run_start == 0:
                        current_cnv_type = cnv_type
                        run_start = pos
                    else:
                        # continue run if not in the chromosome end
                        if pos - run_current_pos < bin_size + 1 and current_cnv_type == cnv_type:
                        #if pos - run_current_pos < bin_size + 1 and current_cnv_type == cnv_type and cov_change < cov_change_threshold:
                            cnv_pos_cand_list.append(int(pos))
                            cnv_cov_cand_list.append(float(cov))
                            # cnv_raw_cov_cand_list.append(float(raw_cov))
                        # break run end of chromosome
                        else:
                            is_building_a_cnv_candidate = False
                            self.append_candidate(sample_origin, bin_size, chromosome_name, cnv_pos_cand_list,
                                                  cnv_cov_cand_list, current_cnv_type)
                            # restart run
                            cnv_pos_cand_list = [int(pos)]
                            cnv_cov_cand_list = [float(cov)]
                            # cnv_raw_cov_cand_list = [float(raw_cov)]
                            run_start = pos
                            current_cnv_type = cnv_type
                # break run
                else:
                    is_building_a_cnv_candidate = False
                    self.append_candidate(sample_origin, bin_size, chromosome_name, cnv_pos_cand_list,
                                          cnv_cov_cand_list, current_cnv_type)
                    # restart run
                    cnv_pos_cand_list = []
                    cnv_cov_cand_list = []
                    # cnv_raw_cov_cand_list = []
                    run_start = pos
                    current_cnv_type = ""
                run_current_pos = pos
            # had nan value --> break indicator on
            else:
                is_building_a_cnv_candidate = False
            idx += 1
        # Append last candidate if possible to the candidate list
        self.append_candidate(sample_origin, bin_size, chromosome_name, cnv_pos_cand_list,
                              cnv_cov_cand_list, current_cnv_type)
        return self.candidate_list
