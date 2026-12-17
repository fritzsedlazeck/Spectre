import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import hashlib
import random

from scipy.stats import ks_2samp, norm

from spectre.analysis import snv_analysis
from spectre.util import logger
from spectre.analysis.coverage_stats import CoverageStatisticsGenome


class CNVMetrics(object):
    def __init__(self, coverage_analysis, exclusion_zones, genome_info, cnv_calls=None,
                 hashname: str = "mock_dataname_of_coverage.csv",ploidy:float=2.0,bin_size:int=1000,
                 output_dir: str = "", is_cancer:bool =False, as_dev: bool = False, debug_dir=""):
        self.as_dev = as_dev
        self.logger = logger.setup_log(__name__, self.as_dev)
        self.coverage_analysis = coverage_analysis
        self.bin_size = bin_size
        self.cnv_calls = cnv_calls
        self.hashname = hashname
        self.ploidy = ploidy
        self.genome_info = genome_info
        self.is_cancer = is_cancer
        self.output_dir = output_dir
        # conversion
        self.df_mosdepth_coverage = None
        self.__convert_coverage_analysis_to_coverage_dataframe()
        self.blacklist_exclusions = None
        self.__convert_blacklist_exclusion_zone(exclusion_zones)
        self.df_coverage_candidate_no_blacklist = None
        self.__prepare_cnv_evaluation()
        self.cnv_exclusion = None
        # calculate threholds for deletion and duplication
        self.del_threshold, self.dup_threshold = None, None
        self.strict_del_threshold, self.strict_dup_threshold = None, None
        # Chromosome specific thresholds
        self.chrom_del_dup_thresholds = {} # holds chrom -> initial/strict -> del/dup thresholds
        self.__init_chrom_thresholds()
        # Noise data
        self.coverage_noise_data = {}
        self.coverage_metrics = {}
        self.__init_coverage_metrics()

        self.debug_dir = debug_dir

    def __init_chrom_thresholds(self):
        """
        Initialize the thresholds for each chromosome
        """
        for chrom in self.genome_info["chr_ploidy"].keys():
            self.chrom_del_dup_thresholds[chrom] = {"initial": {"del": None, "dup": None},
                                            "strict": {"del": None, "dup": None}}

    def __init_coverage_metrics(self):
        self.coverage_metrics = {
            "genome_wide_median":0.0,
            "genome_wide_mean":0.0,
            "genome_wide_mean_q10":0.0,
            "genome_wide_mean_q90":0.0,
            "genome_wide_Q1":0.0,
            "genome_wide_Q3":0.0,
            "genome_std":0.0,
            "normalization_value":0.0,
            "genome_wide_q025":0.0,
            "genome_wide_q5":0.0,
            "genome_wide_q95":0.0,
            "genome_wide_q975":0.0
        }

    def __convert_coverage_analysis_to_coverage_dataframe(self):
        """
        Convert the standard Spectre coverage_analysis into a pandas dataframe, using the minimal required fields
        to evaluate the CNV calls.
        :param coverage_analysis: standard Spectre coverage_analysis dictionary
        :return: pandas dataframe holding at least column values ["chr", "position", "coverage"]
        """
        self.logger.debug(f"Convert Genome analysis to coverage dataframe")
        list_modsepth_coverage = [[key, self.coverage_analysis[key]["cov_data"].positions,
                                   self.coverage_analysis[key]["cov_data"].normalized_cov_ploidy] for key in
                                   self.coverage_analysis.keys()]
        self.df_mosdepth_coverage = pd.DataFrame(list_modsepth_coverage)
        self.df_mosdepth_coverage.columns = ["chr", "position", "coverage"]
        self.df_mosdepth_coverage = self.df_mosdepth_coverage.explode(["position", "coverage"])
        self.df_mosdepth_coverage.reset_index(inplace=True)

    def __convert_cnv_calls_to_exclusions(self):
        """
        Converts the Spectre into a specific form of dictionary, which will be used to perform the statistical
        analysis. Furthermore, the cnv calls play a role in randomly sampling coverage values which will be used
        in the statistical analysis.
        """
        self.logger.debug("Converting cnv calls to exclusion zone")
        result = {}
        for key in self.cnv_calls.keys():
            if key not in result.keys():
                result[key] = []
            for candidate in self.cnv_calls[key]:
                result[key].append({"start": candidate.start, "end": candidate.end, "info": "cnv"})
        self.cnv_exclusion = result

    def __convert_blacklist_exclusion_zone(self, blacklist: dict):
        """
        Converts the given blacklist which contains a dict with lists of tupels into a dict with lists
        and items as dicts.
        :param blacklist: standard Spectre blacklist
        :return:
        """
        self.logger.debug(f"Converting blacklist to exclusion zone")
        result = {}
        for key in blacklist.keys():
            if key not in result.keys():
                result[key] = []
            # convert tupel into dictionary
            for start, end in blacklist[key]:
                result[key].append({"start": start, "end": end, "info": "blacklist"})
        self.blacklist_exclusions = result

    def __merge_dict_with_lists_as_value(self, dict_1: dict, dict_2: dict) -> dict:
        """
        Merges two dictionaries which hold a list as value and creating a completely new dictionary
        in which the lists are appended to the other one.
        :param dict_1: primary dictionary. (values will be first in the merged list)
        :param dict_2: secondary dictionary. (values will be appended to the dict_1 values)
        :return: merged and newly created dictionary
        """
        self.logger.debug("Merging exclusion zones")
        dict_result = dict_1.copy()
        for key in dict_2:
            if key not in dict_1.keys():
                dict_result[key] = dict_2[key].copy()
            else:
                dict_result[key] = [*dict_result[key], *dict_2[key].copy()]
        return dict_result

    def get_exclusion_zones_indices_in_coverage_data(self, df_mosdepth_coverage, dict_excl_zone):
        """
        Gets all mosdepth coverage dataframe indices, which are within the exclusion zone.
        :param df_mosdepth_coverage: dataframe with mosdepth coverage
        :param dict_excl_zone: list of indices
        :return:
        """
        self.logger.debug(f"Getting exclusion zone indices in mosdepth coverage data")
        excl_indices = []
        for excl_key in dict_excl_zone.keys():
            df_chr = df_mosdepth_coverage.loc[df_mosdepth_coverage.chr == excl_key]
            for excl_zone in dict_excl_zone[excl_key]:
                in_excl_zone = df_chr.loc[
                    df_chr.position.between((int(excl_zone["start"]) - 1), int(excl_zone["end"]))].index  # ["index"]

                if len(in_excl_zone) > 0:
                    excl_indices = excl_indices + list(in_excl_zone)
        return excl_indices

    def random_sample_selection(self, df_source, amount_percent: float = 0.1):
        """
        Selecting random samples outside any exclusion zone (blacklist, cnv, ...)
        :param df_source:
        :param amount_percent:
        :return:
        """
        self.logger.debug(f"Generating random coverage sample indices")
        result_hash_of_filename = hashlib.md5(self.hashname.encode()).hexdigest()  # used for the random samples
        random.seed(result_hash_of_filename)

        fraction = amount_percent
        last_index = len(df_source.index) - 1
        cov_window_amount = int(last_index * fraction)

        samples_indices = random.sample(range(0, last_index), cov_window_amount)
        sorted_samples_indices = sorted(samples_indices)
        return sorted_samples_indices

    def get_random_samples_with_specific_length(self, df_source, n_samples: int = 100, n_window_length: int = 1000000,
                                                n_window_value_step: int = 10):
        """
        Calculates n_samples random positions. To account for the window length, the last positions
        (n_window_length/self.bin_size/) are excluded from df_source.
        From each window region only the n_window_value_step values are selected.
        :param df_source: dataframe with ploidy normalized mosdepth coverage
        :param n_samples: number of samples to select
        :param n_window_length: length of the window to select samples from
        :param n_window_value_step: number of values to select from each window
        :return: sorted list of random sample indices
        """
        self.logger.debug(f"Generating random coverage sample indices for noise estimation")
        result_hash_of_filename = hashlib.md5(self.hashname.encode()).hexdigest()  # used for the random samples
        random.seed(result_hash_of_filename)
        # get last index offset
        last_index_offset = int(n_window_length / self.bin_size)
        # get the last position of the coverage data
        last_index = len(df_source.index) - 1 - last_index_offset
        # get random sample start indices
        samples_indices = random.sample(range(0, last_index), n_samples)
        sorted_samples_indices = sorted(samples_indices)

        # get values from each window at n_window_value_step
        result_indices = []
        n_samples_in_window = int(n_window_length / self.bin_size)
        for start_idx in sorted_samples_indices:
            window_idxs = list(range(start_idx, start_idx + n_samples_in_window, n_window_value_step))
            ## get index from dataframe based on window_idxs
            #window_df_idxs = [df_source.index[i] for i in window_idxs]
            #if window_df_idxs[0] > last_index:
            #    pass
            #result_indices += window_idxs
            result_indices.append(window_idxs)

        return result_indices


    def get_z_score(self, cnv_coverage, df_random_sample_coverage):
        """
        Calculating the Z-Score for given cnv coverage values and comparing the mean and sd to the distribution of
        randomly samples coverage datasets
        :param cnv_coverage: list of coverage values
        :param df_random_sample_coverage: dataframe holding randomly selected coverage data
        :return: dictionary with: cnv_call_mean, score (z-score), pvalue, ...
        """
        # self.logger.debug("Performing the Z-Test")
        result = {}
        self.logger.debug("Computing z-score for CNV candidates")
        cnv_coverage = np.array(cnv_coverage)
        cnv_coverage = cnv_coverage[~np.isnan(cnv_coverage)]  # exclude NaN values
        cnv_coverage = cnv_coverage[~np.isinf(cnv_coverage)]  # exclude -inf/inf values

        random_sample_coverage = df_random_sample_coverage["coverage"]
        random_sample_coverage.replace([np.inf, -np.inf], np.nan, inplace=True)  # replace -inf/inf values with nan
        random_sample_coverage = random_sample_coverage.dropna()  # exclude all nan values

        mean = np.mean(cnv_coverage)
        sd = np.std(cnv_coverage)

        # Z score
        z = (np.mean(random_sample_coverage) - mean) / (sd / np.sqrt(len(random_sample_coverage)))
        # pvalue
        z_capped = min(z, 10) if z > 1 else max(-10, z)
        # pvalue = 2 * (1 - norm.cdf(abs(z_capped)))  # Two-tailed test
        pvalue = norm.sf(abs(z_capped)) * 2
        # pvalue = 2 * (1 - norm.cdf(abs(z)))  # Two-tailed test
        gq = -np.log10(pvalue) * 10
        gq_capped = min(60, int(gq))

        result["cnv_call_mean"] = np.nanmean(cnv_coverage)
        result["score"] = z_capped
        result["pvalue"] = pvalue
        result["sample_score"] = gq_capped
        result["statistics"] = None
        result["test_type"] = "z-score"
        return result

    def __prepare_cnv_evaluation(self) -> None:
        """
        Preparing all the necessary variables, to perform the CNV evaluation on the cnv candidates
        :return: None
        """
        self.logger.debug(f"Preparing all parameters for the cnv evaluation")
        df_coverage_candidate = self.df_mosdepth_coverage.copy()
        df_coverage_candidate["blacklist"] = False  # holds only the values if row is in blacklist
        # df_coverage_candidate["cnv"] = False  # holds only values that are in cnv_events
        # df_coverage_candidate["excl_zone"] = False  # holds the combination of blacklist and cnv
        df_coverage_candidate.replace([np.inf, -np.inf], np.nan, inplace=True)
        df_coverage_candidate_no_Nans = df_coverage_candidate.dropna(subset=["coverage"])  # contains no nan values

        # get exclusion indices
        excl_zone_blacklist_indices = self.get_exclusion_zones_indices_in_coverage_data(df_coverage_candidate_no_Nans,
                                                                                        self.blacklist_exclusions)

        # Add exclusion indices
        df_coverage_candidate_no_Nans.iloc[
            excl_zone_blacklist_indices, df_coverage_candidate_no_Nans.columns.get_loc("blacklist")] = True

        # load curated data
        self.df_coverage_candidate_no_blacklist = df_coverage_candidate_no_Nans.loc[~df_coverage_candidate.blacklist]

        # get random samples
        no_blacklist_indices = self.random_sample_selection(self.df_coverage_candidate_no_blacklist, 0.1)
        self.df_coverage_candidate_no_blacklist_random_samples = self.df_coverage_candidate_no_blacklist.iloc[
            no_blacklist_indices]

        # add for later use
        if self.cnv_calls:
            self.__recalculate_exlustion_zone()
        else:
            self.df_coverage_candidate_no_excl_zone_random_samples = self.df_coverage_candidate_no_blacklist_random_samples.copy()

        if self.as_dev:
            # write random samples to file
            self.logger.debug(f"CNV-Metrics: Writing random samples to file")
            self.df_coverage_candidate_no_blacklist_random_samples.to_csv(
                f"{self.output_dir}/debug/cnv_metrics_random_samples.csv.gz", sep="\t", index=False, compression="gzip")

    def __recalculate_exlustion_zone(self) -> None:
        """
        Recalculates the random sample coverage, based on new cnv_calls. This ensures that no coverage sample from
        the blacklist or an existing CNV call will be used to give the CNV calls a score.
        :return: None
        """
        # setup
        # fill in self.cnv_exclusion
        self.__convert_cnv_calls_to_exclusions()
        self.blacklist_cnv_exclusion = self.__merge_dict_with_lists_as_value(self.blacklist_exclusions,
                                                                             self.cnv_exclusion)

        df_coverage_candidate = self.df_mosdepth_coverage.copy()
        # df_coverage_candidate["blacklist"] = False  # holds only the values if row is in blacklist
        # df_coverage_candidate["cnv"] = False  # holds only values that are in cnv_events
        df_coverage_candidate["excl_zone"] = False  # holds the combination of blacklist and cnv
        df_coverage_candidate.replace([np.inf, -np.inf], np.nan, inplace=True)
        df_coverage_candidate_no_Nans = df_coverage_candidate.dropna(subset=["coverage"])  # contains no nan values

        # get inclustion
        # excl_zone_cnv_indices = self.get_exclusion_zones_indices_in_coverage_data(
        #    df_coverage_candidate_no_Nans,self.cnv_exclusion)
        excl_zone_backlist_cnv_indices = self.get_exclusion_zones_indices_in_coverage_data(
            df_coverage_candidate_no_Nans, self.blacklist_cnv_exclusion)

        # Add exclusion indices
        # df_coverage_candidate_no_Nans.loc[excl_zone_cnv_indices, ["cnv"]] = True

        if len(excl_zone_backlist_cnv_indices) > 0:
            df_coverage_candidate_no_Nans.loc[excl_zone_backlist_cnv_indices, "excl_zone"] = True

        # df_coverage_candidate_no_cnv = df_coverage_candidate_no_Nans.loc[df_coverage_candidate.cnv == False]
        self.df_coverage_candidate_no_excl_zone = df_coverage_candidate_no_Nans.loc[df_coverage_candidate.excl_zone == False]

        # Get random samples for samples with the same random
        # no_cnv_indices = self.random_sample_selection(df_coverage_candidate_no_cnv, 0.1)
        # self.df_coverage_candidate_no_cnv_random_samples = df_coverage_candidate_no_cnv.iloc[no_cnv_indices]

        no_excl_zone_indices = self.random_sample_selection(self.df_coverage_candidate_no_excl_zone, 0.1)
        self.df_coverage_candidate_no_excl_zone_random_samples = self.df_coverage_candidate_no_excl_zone.iloc[
            no_excl_zone_indices]
        pass

    def calculate_del_dup_borders_sd_per_chrom_and_ploidy_state(self, sd_clip_n: float = 2.0)->dict:
        """
        Calculate the deletion and duplication thresholds for each chromosome and ploidy state
        :param sd_clip_n: SD multiplier for clipping the random coverage samples
        :return: dictionary with chrom -> initial/strict -> del/dup thresholds
        """
        # TODO: Marked to be removed
        # Calculate for each ploidy state of the chromosome the deletion and duplication thresholds
        # getting the list of chroms for each ploidy state and store it in a dict
        chroms = {}
        for chrom in self.genome_info["chr_ploidy"].keys():
            if self.genome_info["chr_ploidy"][chrom] not in chroms.keys():
                chroms[self.genome_info["chr_ploidy"][chrom]] = []
            chroms[self.genome_info["chr_ploidy"][chrom]].append(chrom)

        # Calculate the deletion and duplication thresholds for each ploidy state
        del_threshold, dup_threshold = 0, 0
        for ploidy_state, chrom_list in chroms.items():
            #if self.ploidy == ploidy_state:
            del_threshold, dup_threshold = self.calculate_del_dup_borders_sd(sd_clip_n, chrom_list, ploidy_state)
            # TODO: Unify with cancer mode here
            for chrom in chrom_list:
                self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = del_threshold
                self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = dup_threshold
        #for ploidy_state, chrom_list in chroms.items():
        #    if self.ploidy != ploidy_state:
        #        # if self.ploidy > ploidy_state, i.e 2>1 :  DEL = DEL - (2-1)
        #        # else i.e 2 < 3 :  DEL = DEL - (2-3) which is the same as DEL = DEL + 1
        #        threshold_diff = self.ploidy - ploidy_state
        #        print(chrom_list, threshold_diff, del_threshold, del_threshold - threshold_diff)
        #        for chrom in chrom_list:
        #            self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = del_threshold - threshold_diff
        #            self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = dup_threshold - threshold_diff
        #        self.logger.debug(f"Calculated thresholds for {' '.join(chrom_list)} "
        #                          f"DEL: {del_threshold - threshold_diff} and DUP: {dup_threshold - threshold_diff}")
        return self.chrom_del_dup_thresholds

    def calculate_del_dup_borders_sd(self, sd_clip_n: float = 2.0, chrom_list: list = None, chr_ploidy: int = 2):
        """
        Determine the deletion and duplication thresholds based on the SD of the randomly selected coverage
        :param sd_clip_n: SD multiplier for clipping the random coverage samples
        :return:
        """
        # TODO: marked to be removed
        #random_sample_mean = float(np.mean(self.df_coverage_candidate_no_excl_zone_random_samples['coverage']))
        # get mean from the random samples where it only contains values which match with the chrom_list
        random_sample_mean = float(
            np.mean(self.df_coverage_candidate_no_excl_zone_random_samples.loc[
                         self.df_coverage_candidate_no_excl_zone_random_samples['chr'].isin(chrom_list)][
                         'coverage']))
        # determine the SD of the random samples without considering the outliers
        #random_sample_sd = float(np.std(self.df_coverage_candidate_no_excl_zone_random_samples['coverage']))
        random_sample_sd = float(np.std(self.df_coverage_candidate_no_excl_zone_random_samples.loc[
                         self.df_coverage_candidate_no_excl_zone_random_samples['chr'].isin(chrom_list)][
                         'coverage']))
        # select only coverage values which are less than the mean + (SD * sd_clip_n), to avoid extreme outliers
        if chr_ploidy == 1:
            sd_clip_n += 1.0  # for haploid genomes, we use a lower SD multiplier

        del_threshold = random_sample_mean - (random_sample_sd * sd_clip_n)
        dup_threshold = random_sample_mean + (random_sample_sd * sd_clip_n)

        del_threshold, dup_threshold = self.check_del_dup_borders(del_threshold, dup_threshold, chr_ploidy)

        return del_threshold, dup_threshold

    #def calculate_del_dup_borders_sd(self):

    def calculate_del_dup_borders_quantile_per_chrom_and_ploidy_state(self, left_quantile: float = 0.1, right_quantile: float = 0.9)->dict:
        """
        Determine the deletion and duplication thresholds based on the quantiles of the randomly selected coverage
        :param left_quantile: DEL threshold quantile 10th quantile
        :param right_quantile: DUP threshold quantile 90th quantile
        :return: dictionary with chrom -> initial/strict -> del/dup thresholds
        """
        # Calculate for each ploidy state of the chromosome the deletion and duplication thresholds
        # getting the list of chroms for each ploidy state and store it in a dict
        chroms = {}
        for chrom in self.genome_info["chr_ploidy"].keys():
            if self.genome_info["chr_ploidy"][chrom] not in chroms.keys():
                chroms[self.genome_info["chr_ploidy"][chrom]] = []
            chroms[self.genome_info["chr_ploidy"][chrom]].append(chrom)

        # Calculate the deletion and duplication thresholds for each ploidy state
        del_threshold, dup_threshold = 0, 0
        strict_del_threshold, strict_dup_threshold = 0, 0
        for ploidy_state, chrom_list in chroms.items():
            #if self.ploidy == ploidy_state:
            #del_threshold, dup_threshold = self.calculate_del_dup_borders_quantile(0.1, 0.9,chrom_list, ploidy_state)
            #strict_del_threshold, strict_dup_threshold = self.calculate_del_dup_borders_quantile(0.025, 0.975,chrom_list, ploidy_state)
            strict_dup_threshold = self.coverage_metrics['genome_wide_q975']/self.coverage_metrics["genome_wide_median"]*ploidy_state
            inital_dup_threshold = self.coverage_metrics['genome_wide_mean_q90']/self.coverage_metrics["genome_wide_median"]*ploidy_state
            inital_del_threshold = self.coverage_metrics['genome_wide_mean_q10']/self.coverage_metrics["genome_wide_median"]*ploidy_state
            strict_del_threshold = self.coverage_metrics['genome_wide_q025']/self.coverage_metrics["genome_wide_median"]*ploidy_state
            final_del_threshold, final_dup_threshold = self.check_del_dup_borders(inital_del_threshold, inital_dup_threshold, ploidy_state)
            final_del_strict_threshold, final_dup_strict_threshold = self.check_del_dup_borders(strict_del_threshold, strict_dup_threshold, ploidy_state)
            pass
            for chrom in chrom_list:
                self.chrom_del_dup_thresholds[chrom]["initial"]["del"] = final_del_threshold
                self.chrom_del_dup_thresholds[chrom]["initial"]["dup"] = final_dup_threshold
                self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = final_del_strict_threshold
                self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = final_dup_strict_threshold
        #for ploidy_state, chrom_list in chroms.items():
        #    if self.ploidy != ploidy_state:
        #        del_threshold_new, dup_threshold_new = self.calculate_del_dup_borders_quantile(left_quantile, right_quantile,
        #                                                                               chrom_list, ploidy_state)
        #        # if self.ploidy > ploidy_state, i.e 2>1 :  DEL = DEL - (2-1)
        #        # else i.e 2 < 3 :  DEL = DEL - (2-3) which is the same as DEL = DEL + 1
        #        threshold_diff = self.ploidy - ploidy_state
        #        #print(chrom_list, threshold_diff, del_threshold, del_threshold - threshold_diff)
        #        for chrom in chrom_list:
        #            self.chrom_del_dup_thresholds[chrom]["initial"]["del"] = del_threshold - threshold_diff
        #            self.chrom_del_dup_thresholds[chrom]["initial"]["dup"] = dup_threshold - threshold_diff
        #        self.logger.debug(f"Calculated thresholds for {' '.join(chrom_list)} "
        #                          f"DEL: {del_threshold - threshold_diff} and DUP: {dup_threshold - threshold_diff}")
        return self.chrom_del_dup_thresholds

    def calculate_del_dup_borders_quantile(self, left_quantile: float = 0.1, right_quantile: float = 0.9,
                                           chrom_list: list = None, chr_ploidy: int = 2):
        """
        Determine the deletion and duplication thresholds based on the quantiles of the randomly selected coverage
        :param left_quantile: DEL threshold quantile 10th quantile
        :param right_quantile: DUP threshold quantile 90th quantile
        :param chrom_list:
        :param chr_ploidy:
        :return:
        """
        self.logger.debug(f"Calculating DEL/DUP thresholds based on quantiles: {left_quantile} and {right_quantile}")
        mean = float(np.nanmean(
            self.df_coverage_candidate_no_excl_zone_random_samples.loc[
                self.df_coverage_candidate_no_excl_zone_random_samples['chr'].isin(chrom_list)]['coverage']))
        # determine the SD of the random samples without considering the outliers
        sd_estimate = float(np.nanstd(
            self.df_coverage_candidate_no_excl_zone_random_samples.loc[
                self.df_coverage_candidate_no_excl_zone_random_samples['chr'].isin(chrom_list)]['coverage']))
        # select only coverage values which are less than the mean + (SD * sd_clip_n), to avoid extreme outliers
        sd_clip_n = 5  # SD multiplier for clipping the random coverage samples
        #if chr_ploidy == 1:
        #    sd_clip_n -=1  # for haploid genomes, we use a lower SD multiplier
        df_random_clipped = self.df_coverage_candidate_no_excl_zone_random_samples.loc[
            self.df_coverage_candidate_no_excl_zone_random_samples['chr'].isin(chrom_list)]['coverage'][
            self.df_coverage_candidate_no_excl_zone_random_samples['coverage'] < mean + (sd_clip_n * sd_estimate)]

        del_threshold = df_random_clipped.quantile(left_quantile)
        dup_threshold = df_random_clipped.quantile(right_quantile)

        del_threshold, dup_threshold = self.check_del_dup_borders(del_threshold, dup_threshold, chr_ploidy)
        self.logger.debug(f"Calculated thresholds for {' '.join(chrom_list)} "
                          f"DEL: {del_threshold} and DUP: {dup_threshold}")
        return del_threshold, dup_threshold

    def check_del_dup_borders(self, del_threshold: float, dup_threshold: float, chr_ploidy: int) -> tuple:
        self.logger.debug(f"CNV-Metrics: Calculated thresholds for DEL: {del_threshold} and DUP: {dup_threshold}")
        error_margin = 0.075  # error margin in extreme cases
        ploidy_step = 1 # default ploidy step is 1
        #if chr_ploidy == 1:
        #    error_margin = 0.1
        if not self.is_cancer:
            # If cancer mode is present no check of thresholds between ploidy -/+ 1 is performed
            if del_threshold < chr_ploidy - ploidy_step + error_margin:
                self.logger.warning(
                    f"Estimated DEL threshold {del_threshold} is under the allowed minimum threshold of {chr_ploidy - 1}. ")
                del_threshold = chr_ploidy - ploidy_step + error_margin
                self.logger.warning(f"Using fallback to threshold of: {del_threshold}")
            if dup_threshold > chr_ploidy + ploidy_step - error_margin:
                self.logger.warning(
                    f"Estimated DUP threshold {dup_threshold} is over the allowed maximum threshold of {chr_ploidy + 1}. ")
                dup_threshold = chr_ploidy + ploidy_step - error_margin
                self.logger.warning(f"Using fallback to threshold of: {dup_threshold}")
        return del_threshold, dup_threshold

    def set_del_dup_borders_snv(self, snv_derived_stats: CoverageStatisticsGenome):
        #SNV derived initial thresholds
        # Calculate for each ploidy state of the chromosome the deletion and duplication thresholds
        # getting the list of chroms for each ploidy state and store it in a dict
        chroms = {}
        for chrom in self.genome_info["chr_ploidy"].keys():
            if self.genome_info["chr_ploidy"][chrom] not in chroms.keys():
                chroms[self.genome_info["chr_ploidy"][chrom]] = []
            chroms[self.genome_info["chr_ploidy"][chrom]].append(chrom)

        # Calculate the deletion and duplication thresholds for each ploidy state
        del_threshold, dup_threshold = 0, 0
        sd_clip_n = 2.5
        for ploidy_state, chrom_list in chroms.items():
            # Version 34d,e
            #if self.ploidy == ploidy_state:
            #ploidy_norm = snv_derived_stats.median/ploidy_state
            #strict_norm = (snv_derived_stats.median - snv_derived_stats.std_dev * 1) / ploidy_state
            #del_threshold, dup_threshold = snv_derived_stats.quantile10/snv_derived_stats.median, snv_derived_stats.quantile90/snv_derived_stats.median
            #del_threshold_ploidy = snv_derived_stats.quantile10/ploidy_norm
            #dup_threshold_ploidy = snv_derived_stats.quantile90/ploidy_norm
            #del_strict_threshold_ploidy = (snv_derived_stats.quantile10-snv_derived_stats.std_dev*1)/strict_norm
            #dup_strict_threshold_ploidy = (snv_derived_stats.quantile90-snv_derived_stats.std_dev*1)/strict_norm
            #
            #final_del_threshold, final_dup_threshold = self.check_del_dup_borders(del_threshold_ploidy, dup_threshold_ploidy, ploidy_state)
            #final_del_strict_threshold, final_dup_strict_threshold = self.check_del_dup_borders(del_strict_threshold_ploidy, dup_strict_threshold_ploidy, ploidy_state)

            # TODO!!!
            #  Version 35.d,e
            chrom_ploidy_reducer = self.ploidy - ploidy_state # Compensate for different ploidy count of chromosomes

            # DUP
            # (median + (sd * sd_clip_n))/ median + 1 - chrom_ploidy_reducer# Strict DUP
            #strict_dup_threshold = (snv_derived_stats.median+(snv_derived_stats.std_dev * sd_clip_n))/snv_derived_stats.median+1-chrom_ploidy_reducer
            strict_dup_threshold = (snv_derived_stats.quantile975/snv_derived_stats.median) * ploidy_state
            # (q90/median)+ploidy_state - 1  - chrom_ploidy_reducer # Init DUP
            #inital_dup_threshold = (snv_derived_stats.quantile90/snv_derived_stats.median) + self.ploidy -1 -chrom_ploidy_reducer
            inital_dup_threshold = (snv_derived_stats.quantile90/snv_derived_stats.median) * ploidy_state
            # DEL
            # (q10/median)+ploidy_state - 1  - chrom_ploidy_reducer # Init DEL
            #inital_del_threshold = (snv_derived_stats.quantile10/snv_derived_stats.median) + self.ploidy -1 -chrom_ploidy_reducer
            inital_del_threshold = (snv_derived_stats.quantile10/snv_derived_stats.median) * ploidy_state
            # (median - (sd * sd_clip_n))/ median +1  - chrom_ploidy_reducer # Strict DEL
            #strict_del_threshold = (snv_derived_stats.median-(snv_derived_stats.std_dev * sd_clip_n))/snv_derived_stats.median+1-chrom_ploidy_reducer
            strict_del_threshold = (snv_derived_stats.quantile025/snv_derived_stats.median) * ploidy_state

            final_del_threshold, final_dup_threshold  = self.check_del_dup_borders(inital_del_threshold, inital_dup_threshold, ploidy_state)
            final_del_strict_threshold, final_dup_strict_threshold = self.check_del_dup_borders(strict_del_threshold, strict_dup_threshold, ploidy_state)
            pass
            for chrom in chrom_list:
                self.chrom_del_dup_thresholds[chrom]["initial"]["del"] = final_del_threshold
                self.chrom_del_dup_thresholds[chrom]["initial"]["dup"] = final_dup_threshold
                self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = final_del_strict_threshold
                self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = final_dup_strict_threshold
            pass
        pass

    def set_del_dup_borders_cancer(self, snv_derived_stats: CoverageStatisticsGenome, tumor_purity: float = 1.0, use_stdev: float=0):
        # We assume that the control is ploidy 2, so after normalization the median coverage should also 2
        # Quantiles 15,85 for candidates
        ploidy_norm = snv_derived_stats.median/self.ploidy
        self.logger.debug(f"Setting DEL/DUP thresholds based on quantiles 10% and 90% based on SVN data")
        self.del_threshold = snv_derived_stats.quantile15/ploidy_norm
        self.dup_threshold = snv_derived_stats.quantile85/ploidy_norm
        # strict for final
        if use_stdev != 0:
            # based on STDEV
            del_threshold = np.nanmax([snv_derived_stats.median-(snv_derived_stats.std_dev*use_stdev)/ploidy_norm,
                                       self.ploidy-1])
            dup_threshold = np.nanmax([snv_derived_stats.median+(snv_derived_stats.std_dev*use_stdev)/ploidy_norm,
                                       self.ploidy+1.25])
        else:
            # quantile based (10,90)
            del_threshold = np.nanmax([snv_derived_stats.quantile10/ploidy_norm,
                                       self.ploidy-1])
            dup_threshold = np.nanmin([snv_derived_stats.quantile90/ploidy_norm,
                                       self.ploidy+1.25])
        self.logger.debug(f'Before tumor purity: {del_threshold}, {self.del_threshold}, | 2 | {self.dup_threshold}, {dup_threshold}')
        self.strict_del_threshold = del_threshold
        self.strict_dup_threshold = dup_threshold
        # Compute the tumor purity aware thresholds
        """
        We assume that the tumor pusity will be affected by 2*C where C is the amount_percent of controls sample contaminant
        with C = 1-tumor_purity (tpur)
        the thresholds will be updated as follows:
        DEL = del*tpur + 2*C
        DUP = dup*tpur + 2*C
        This applies to both initial and strict threshols
        """
        self.del_threshold = (self.del_threshold * tumor_purity) + (2 * (1-tumor_purity))
        self.dup_threshold = (self.dup_threshold * tumor_purity) + (2 * (1-tumor_purity))
        self.strict_del_threshold = (self.strict_del_threshold * tumor_purity) + (2 * (1-tumor_purity))
        self.strict_dup_threshold = (self.strict_dup_threshold * tumor_purity) + (2 * (1-tumor_purity))
        del_threshold, dup_threshold = self.check_del_dup_borders(del_threshold, dup_threshold, chr_ploidy)

        self.logger.debug(f'Tumor purity: {del_threshold}, {self.del_threshold}, | 2 | {self.dup_threshold}, {dup_threshold}')

        # FIXME: Updating the thresholds for each chromosome based on the ploidy state
        chroms = {}
        for chrom in self.genome_info["chr_ploidy"].keys():
            if self.genome_info["chr_ploidy"][chrom] not in chroms.keys():
                chroms[self.genome_info["chr_ploidy"][chrom]] = []
            chroms[self.genome_info["chr_ploidy"][chrom]].append(chrom)

        # Calculate the deletion and duplication thresholds for each ploidy state
        del_threshold, dup_threshold = 0, 0
        for ploidy_state, chrom_list in chroms.items():
            if self.ploidy == ploidy_state:
                for chrom in chrom_list:
                    #Inital thresholds
                    self.chrom_del_dup_thresholds[chrom]["initial"]["del"] = self.del_threshold
                    self.chrom_del_dup_thresholds[chrom]["initial"]["dup"] = self.dup_threshold
                    # Strict thresholds
                    self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = self.strict_del_threshold
                    self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = self.strict_dup_threshold
        # Where ploidy state does not match update accordingly
        for ploidy_state, chrom_list in chroms.items():
            if self.ploidy != ploidy_state:
                # if self.ploidy > ploidy_state, i.e 2>1 :  DEL = DEL - (2-1)
                # else i.e 2 < 3 :  DEL = DEL - (2-3) which is the same as DEL = DEL + 1
                threshold_diff = self.ploidy - ploidy_state
                # print(chrom_list, threshold_diff, del_threshold, del_threshold - threshold_diff)
                for chrom in chrom_list:
                    # Initial thresholds
                    self.chrom_del_dup_thresholds[chrom]["initial"]["del"] = self.del_threshold - threshold_diff
                    self.chrom_del_dup_thresholds[chrom]["initial"]["dup"] = self.dup_threshold - threshold_diff
                    # Strict thresholds
                    self.chrom_del_dup_thresholds[chrom]["strict"]["del"] = self.strict_del_threshold - threshold_diff
                    self.chrom_del_dup_thresholds[chrom]["strict"]["dup"] = self.strict_dup_threshold - threshold_diff
                self.logger.debug(f"Calculated thresholds for {' '.join(chrom_list)} "
                                  f"DEL: {del_threshold - threshold_diff} and DUP: {dup_threshold - threshold_diff}")
        return self.chrom_del_dup_thresholds


    def evaluate_cnvs(self, refined_cnvs: bool = False):
        """
        Evaluating all submitted CNV calls, by applying statistical tests. Optionally, plotting the location of the CNVs
        on the global coverage samples per chr.
        """
        self.logger.debug("Evaluating all CNVs")

        if self.cnv_calls is not None:
            self.logger.debug("Recalculating")
            self.__recalculate_exlustion_zone() # Recalculate the exclusion zone to avoid accounting for regions when new thresholds are calculated

        #self.logger.info(f"DEL border:{self.del_threshold} \t DUP border:{self.dup_threshold}")
        #border_del = self.del_threshold
        #border_dup = self.dup_threshold

        for cnv_chr in self.cnv_calls.keys():
            for cnv in self.cnv_calls[cnv_chr]:
                # Z-Test 2 - DIY
                if refined_cnvs:
                    cnv_metrics_Z = self.get_z_score(cnv.cov, self.df_coverage_candidate_no_excl_zone_random_samples)
                else:
                    cnv_metrics_Z = {}
                    cnv_metrics_Z["statistics"] = None
                    cnv_metrics_Z["score"] = 0
                    cnv_metrics_Z["pvalue"] = 0
                    cnv_metrics_Z["sample_score"] = 0
                    cnv_metrics_Z["cnv_call_mean"] = np.nanmean(cnv.cov)
                cnv.set_final_cn_status()
                cnv.statistics["z-score"] = {"statistics": cnv_metrics_Z["statistics"],
                                             "score": cnv_metrics_Z["score"],
                                             "pvalue": cnv_metrics_Z["pvalue"],
                                             "sample_score": cnv_metrics_Z["sample_score"]}


    def get_del_dup_thresholds(self, chromosome, strict: bool = False):
        """
        Get the deletion and duplication thresholds for a specific chromosome
        :param chromosome: chromosome name
        :param strict: use strict thresholds
        :return: deletion and duplication thresholds
        """

        del_threshold = self.chrom_del_dup_thresholds[chromosome]["initial"]["del"]
        dup_threshold = self.chrom_del_dup_thresholds[chromosome]["initial"]["dup"]
        if strict:
            del_threshold = self.chrom_del_dup_thresholds[chromosome]["strict"]["del"]
            dup_threshold = self.chrom_del_dup_thresholds[chromosome]["strict"]["dup"]

        if del_threshold < 0:
            del_threshold = 0
        return del_threshold, dup_threshold

    def calculate_sample_noise_distribution(self, n: int = 100, window_length: int = 1000000, value_step_size=10):
        """
        Calculates the sample noise distribution for the given coverage data. It takes 100 samples with size of 100 MB.
        From each window every bin_size_steps value is taken into consideratioin for the statistics. For every window a
        delta is calculated which is used to determine the sd and mean.
        :param n: number of samples
        :param window_length: size of the window
        :param value_step_size: step size of the values in the bin
        """
        # using self.df_coverage_candidate_no_blacklist has no blacklist
        # 1) Get random samples indices from the coverage data
        random_samples_indices = self.get_random_samples_with_specific_length(
            df_source=self.df_coverage_candidate_no_excl_zone_random_samples,
            n_samples=n, n_window_length=window_length, n_window_value_step=value_step_size)
        # 2) Get random coverage data based on the indices
        #df_random_samples_coverage = self.df_coverage_candidate_no_excl_zone_random_samples.iloc[random_samples_indices]
        # Get random coverage data based on the indices. add column based on the indices in the first loop
        df_random_samples_coverage = pd.DataFrame()
        cnt = 0
        for idx in random_samples_indices:
            df_tmp = self.df_coverage_candidate_no_excl_zone_random_samples.iloc[idx].copy()
            df_tmp["random_sample_index"] = cnt
            df_random_samples_coverage = pd.concat([df_random_samples_coverage, df_tmp])
            cnt += 1
        # 3) For each window calculate the delta of the coverage values
        df_random_samples_coverage["delta"] = df_random_samples_coverage["coverage"].diff()
        # 3.2) Get sd for delta values of each random_sample_index
        sd_delta_values_from_random_samples = df_random_samples_coverage.groupby("random_sample_index")["delta"].std()
        sd_delta_values_q5 = sd_delta_values_from_random_samples.quantile(0.05)

        # 4) For each window calculate the mean and sd
        sample_delta_mean = np.nanmean(df_random_samples_coverage["delta"])
        sample_delta_sd = np.std(df_random_samples_coverage["delta"])

        # FIXME: tmp output of random coverage data
        if self.as_dev:
            self.logger.debug(f"CNV-Metrics: Writing random samples for noise estimation to file")
            df_random_samples_coverage.to_csv(
                f"{self.output_dir}/debug/cnv_metrics_random_samples_noise_estimation.csv.gz", sep="\t", index=False,
                compression="gzip")

        # get 5% and 95% quantile of the delta
        self.coverage_noise_data = {
            "mean": sample_delta_mean,
            "sd": sample_delta_sd,
            "sd_delta_diff_q5": sd_delta_values_q5,  # 5% quantile of the std deviation of the delta values
            "quantile_5": df_random_samples_coverage["delta"].quantile(0.05),
            "quantile_49": df_random_samples_coverage["delta"].quantile(0.49), # 49% quantile of the delta values
            "quantile_51": df_random_samples_coverage["delta"].quantile(0.51), # 51% quantile of the delta values
            "quantile_95": df_random_samples_coverage["delta"].quantile(0.95)
        }
