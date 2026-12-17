import polars as pl
import numpy as np
from scipy.ndimage import gaussian_filter1d


class AdaptiveCoverageNormalization:
    def __init__(self,genome_wide_median,chrom_ploidy, ploidy,debug_dir,as_dev):
        self.ploidy = ploidy
        self.chrom_ploidy = chrom_ploidy
        self.genome_wide_median = genome_wide_median
        self.modifier = 0.75

        # Smoothing
        self.smoothing_sigma = 50
        self.window_size = 1000

        self.smoothed_cov = np.array([])
        self.positions = np.array([])
        self.valid_indices = np.array([])
        self.valid_cov_values = np.array([])
        self.pl_df_mosdepth = None
        self.pl_df_region_metrics = None

        self.debug_dir = debug_dir
        self.as_dev = as_dev

        #Filtering
        self.minim_distance = 1000000 # 1MB
        pass

    def __chrom_setup(self,pl_df_mosdepth, chrom):
        # 1. Setup
        self.pl_df_mosdepth = pl_df_mosdepth
        # 1.1 Smoothing the coverage signal
        self.smoothed_cov = self.__smooth_coverage(chrom, sigma=self.smoothing_sigma)
        # 1.2 Extract valid positions
        self.positions = pl_df_mosdepth.filter(pl.col("chrom") == chrom).collect()["pos"]
        # 1.3 Getting valid indices where coverage is not NaN (indicating a blacklisted region)
        self.valid_indices = np.where(~np.isnan(self.smoothed_cov))[0]
        # 1.4 Extracting valid coverage values corresponding to valid indices
        self.valid_cov_values = self.smoothed_cov[self.valid_indices]


    def __smooth_coverage(self, chrom, sigma=50):
        """
        Smooths the coverage signal using a Gaussian filter to reduce noise.
        @param pl_df_mosdepth: Polars DataFrame containing mosdepth coverage data.
        @param chrom: Chromosome to filter the coverage data for.
        @param sigma: Standard deviation for the Gaussian filter, controlling the degree of smoothing.
        @return: Smoothed coverage values for the specified chromosome in form of a numpy array.
        """
        return np.array(gaussian_filter1d(self.pl_df_mosdepth.filter(pl.col("chrom")==chrom).collect()["cov"], sigma=sigma))

    def __get_rolling_median(self, chrom, window_size=1000):
        """
        Computes the rolling median of the coverage signal to capture local trends.
        @param pl_df_mosdepth: Polars DataFrame containing mosdepth coverage data.
        @param chrom: Chromosome to filter the coverage data for.
        @param window_size: Size of the rolling window for median calculation.
        @return: Rolling median values for the specified chromosome in form of a numpy array.
        """
        return np.array(self.pl_df_mosdepth.filter(pl.col("chrom")==chrom).collect()["cov"].rolling_median(window_size))

    def __filtering_out_too_small_regions(self, positions_change_indices,positions, minimum_distance=1000000):
        """
        Filters out any position that is smaller as the minimum distance (1MB).
        @param positions_change_indices: List of indices where significant coverage changes occur.
        @param minimum_distance: Minimum distance (in base pairs) required between significant coverage change points
         to be considered valid to avoid impact of noisy regions.

        """
        if len(positions_change_indices) < 2:
            return positions_change_indices
        new_positions_change_indices = []
        i = 0
        while i < len(positions_change_indices) - 1:
            start_idx = int(positions_change_indices[i])
            end_idx = int(positions_change_indices[i + 1])
            start_positions = positions[start_idx]
            end_positions = positions[end_idx]
            distance = end_positions - start_positions
            if distance >= minimum_distance:
                new_positions_change_indices.append(start_idx)
            else:
                # If the distance is too small, we skip the next index as well to avoid noisy regions
                i += 1
            i += 1
        return new_positions_change_indices

    def __calculate_position_change_idx(self, chrom):
        """
        Identifies positions where the coverage signal changes coverage levels over long distances.
        @param pl_df_mosdepth: Polars DataFrame containing mosdepth coverage data.
        @param chrom: Chromosome to filter the coverage data for.
        @return: Indices of positions where significant coverage changes occur.
        """

        # 2. Rolling median
        # 2.1 Calculating the rolling median of the coverage signal to capture local trends with low noise
        rolling_median_cov = self.__get_rolling_median(chrom, window_size=self.window_size)
        # 2.2 Extracting rolling median statistics corresponding to valid indices
        rm_median = np.nanmedian(rolling_median_cov)
        rm_sd = np.nanstd(rolling_median_cov)

        # 3. Identifying significant coverage changes
        # 3.1 Calculating the positions where the valid coverage signal crosses statistical thresholds (median&sd)
        is_above = self.valid_cov_values > rm_median + rm_sd * self.modifier
        is_below = self.valid_cov_values < rm_median - rm_sd * self.modifier
        # 3.2 Identifying regions where the points where the coverage corsses the thresholds
        change_positions_above = self.valid_indices[np.where(np.diff(is_above))[0] + 1]
        change_positions_below = self.valid_indices[np.where(np.diff(is_below))[0] + 1]
        # 3.3 Combining the change points and sorting them
        positions_change_indices = sorted(list(change_positions_above) + list(change_positions_below))

        # 4. Filtering out too small regions
        # 4.1 Filtering out any position that is smaller as the minimum distance (1MB) to avoid impact of noisy regions
        filtered_positions_change_indices = [0] + self.__filtering_out_too_small_regions(positions_change_indices, self.positions, minimum_distance=self.minim_distance) + [len(self.positions)]
        return filtered_positions_change_indices

    def __get_metrics(self, _start_idx, _end_idx):
        """
        Computes coverage metrics for a given region defined by start and end indices.
        @param _start_idx: Starting index of the region.
        @param _end_idx: Ending index of the region.
        @return: A dictionary containing the start and end positions, median coverage, standard deviation of coverage,
         and the first and third quartiles of coverage for the specified region.
        """
        start_idx = int(_start_idx)
        end_idx = int(_end_idx)
        start = int(self.positions[start_idx])
        end = int(self.positions[end_idx-1])
        median_cov = float(round(np.nanmedian(self.smoothed_cov[start_idx:end_idx]), 3))
        sd_cov = float(round(np.nanstd(self.smoothed_cov[start_idx:end_idx]), 3))
        q1 = float(round(np.nanquantile(self.smoothed_cov[start_idx:end_idx], 0.25), 3))
        q3 = float(round(np.nanquantile(self.smoothed_cov[start_idx:end_idx], 0.75), 3))
        return {
            "start_idx": start_idx,
            "end_idx": end_idx,
            "start": start,
            "end": end,
            "median_cov": median_cov,
            "sd_cov": sd_cov,
            "q1_cov": q1,
            "q3_cov": q3
        }

    def __merge_and_get_chrom_metrics(self, positions_change_indices,chrom):
        if len(positions_change_indices) < 2:
            return []
        if len(positions_change_indices) == 2:
            return [self.__get_metrics(positions_change_indices[0], positions_change_indices[1])]
        chrom_metrics = []
        final_start_idx = positions_change_indices[0]
        final_end_idx = positions_change_indices[1]
        final_region_merged = False
        i = 2
        while i < len(positions_change_indices):
            next_region_end_idx = positions_change_indices[i]
            # Get metrics for the current region and the next region
            first_region = self.__get_metrics(final_start_idx, final_end_idx)
            next_region = self.__get_metrics(final_end_idx, next_region_end_idx)
            # checking if median levels are similar to merge regions
            first_median = round(first_region["median_cov"], 3)
            next_median = round(next_region["median_cov"], 3)

            if first_median - first_region['sd_cov'] <= next_median <= first_median + first_region['sd_cov']:
                # If similar, merge the regions by updating the end index of the current region
                final_end_idx = next_region_end_idx
                final_region_merged = True
            else:
                # If not similar, save the current region metrics and start a new region
                chrom_metrics.append(first_region)
                final_start_idx = final_end_idx
                final_end_idx = next_region_end_idx
                final_region_merged = False
            i += 1
        # Add the last region metrics
        if final_region_merged:
            chrom_metrics.append(self.__get_metrics(final_start_idx, final_end_idx))
        else:
            # can use next_region as the last region since it was not merged and already calculated
            chrom_metrics.append(next_region)
        return chrom_metrics

    def __convert_chrom_metrics_to_pl_df(self, chrom_metrics, chrom):
        pl_df_region_metrics = pl.DataFrame(
            chrom_metrics,
        schema=["start_idx", "end_idx", "start", "end", "median_cov", "sd_cov", "q1_cov", "q3_cov"],
        orient="row" ).lazy()
        pl_df_region_metrics = pl_df_region_metrics.with_columns(
            pl.lit(chrom).alias("chrom")
        ).with_row_index("range_id")
        return pl_df_region_metrics

    def __calculate_chrom_metrics_for_normalizing(self, pl_df_region_metrics):
        # Applying statistics plan to complete the whole genome.
        self.df_mosdepth_cov_range_insight = (self.pl_df_mosdepth.join_where(
            pl_df_region_metrics,
            pl.col("chrom") == pl.col("chrom_right"),
            pl.col("pos") >= pl.col("start"),
            pl.col("pos") < pl.col("end")
        ).group_by("range_id","chrom","start","end")
        .agg(iqr=pl.col("cov").quantile(0.75) - pl.col("cov").quantile(0.25),
             mean=pl.col("cov").mean(),
             median=pl.col("cov").median(),
             sd=pl.col("cov").std(),
             mad=(pl.col("cov")-pl.col("cov").median()).abs().median(),
             count=pl.len()
             ))
        tmp_pl_df_mosdepth = self.pl_df_mosdepth.collect()
        tmp_df_mosdepth_cov_range_insight = self.df_mosdepth_cov_range_insight.collect()
        pass

    def __get_penalization_factor_alpha(self):
        """
        If the genome wide median of coverage is under 30X alpha increases in a linear fashion. When the coverage is 30X
        alpha should be 1.0 and increase to 2.5 when the coverage is at 15X.
        """
        #alpha = 1.0
        #if self.genome_wide_median < 30:
        clamped_m = max(10, min(30, self.genome_wide_median))
        alpha = 1.0 + (2.5 - 1.0) * (30 - clamped_m) / (30 - 15)
        return alpha


    def __normalize_coverage(self,chrom):
        """
        Normalization using the mad
        """
        alpha = self.__get_penalization_factor_alpha()
        chrom_ploidy = self.chrom_ploidy[chrom]

        tmp_pl_df_mosdepth = self.pl_df_mosdepth.collect()
        tmp_df_mosdepth_cov_range_insight = self.df_mosdepth_cov_range_insight.collect()
        pass

        df_final_normalized_cov = self.pl_df_mosdepth.join_where(
            self.df_mosdepth_cov_range_insight,
            pl.col("chrom") == pl.col("chrom_right"),
            pl.col("pos") >= pl.col("start"),
            pl.col("pos") <= pl.col("end")
        ).with_columns(
            normalization= pl.when(pl.col("cov")==0.0).then(pl.col("cov")).otherwise(
            ((pl.col("median")+((pl.col("cov")-pl.col("median"))/(1+alpha*(pl.col("mad")-1))))/self.genome_wide_median)*chrom_ploidy)
        )
        return df_final_normalized_cov.filter(pl.col("chrom") == chrom).select(["pos","normalization"]).collect().to_pandas()

    def __rolling_median_normalization_coverage_v2(self, chrom):
        alpha = self.__get_penalization_factor_alpha()
        chrom_ploidy = self.chrom_ploidy[chrom]
        # TODO: Missing 150KB in front an END... around black listed regions!
        df_final_normalized_cov = self.pl_df_mosdepth.with_columns([
            # Step 1: Calculate the Dynamic Local Median
            # This replaces pre-calculated "median" column.
            # Large window --> it doesn't 'follow' the 10-point peaks.
            pl.col("cov")
            .rolling_median(window_size=500, center=True,min_samples=1).forward_fill().backward_fill()
            .alias("dynamic_median"),
            # Step 2: Detrend using the same baseline --> Centers around 0
            (pl.col("cov") - pl.col("cov").rolling_median(window_size=500, center=True,min_samples=1))
            .alias("detrended")
        ]).with_columns([
            # Step 3: Local Noise Floor (MAD) --> Noise around 300bin window + fill to not loose info
            ((pl.col("detrended") - pl.col("detrended").rolling_median(window_size=300, center=True,min_samples=1)).forward_fill().backward_fill()
             .abs()
             .rolling_median(window_size=300, center=True) + 1e-6)
            .alias("local_mad")
        ]).with_columns([
            # Step 4: Sharpened Noise Gate --> penalize small jitters
            # small deviation to mad --> MAD*5=small
                ((pl.col("detrended").abs() / (pl.col("local_mad") * 5))
            .clip(upper_bound=1.0)
            .pow(2))
            .alias("gate")
        ]).with_columns([
            # If 0 .. signal = 0
            pl.when(pl.col("cov")==0.0).then(pl.col("cov")).otherwise(
            # Step 5: Final Hybrid Scaling using the Dynamic Median
            (pl.col("dynamic_median") +
             (
                (pl.col("detrended") * pl.col("gate")) +
                # Dampening function --> Robust z-score compression
                (
                        (pl.col("detrended") / (1 + alpha * (pl.col("local_mad") - 1)).clip(lower_bound=1.0))
                        * (1 - pl.col("gate"))
                )
             )
            )
            ## Accounting for chrom ploidy and genome-wide median
            / self.genome_wide_median * chrom_ploidy / (chrom_ploidy/self.ploidy))
            .alias("compressed_signal")
        ])
        if self.as_dev:
            # Printing out all data columns to csv
            df_final_normalized_cov.sink_csv(rf"{self.debug_dir}/adaptive_normalization_{chrom}.csv")
        return df_final_normalized_cov.filter(pl.col("chrom") == chrom).select(["pos","compressed_signal"]).collect().to_pandas()


    def run(self, pl_df_mosdepth, chrom):
        # 1. Setup
        # 1.1 Preparing data
        self.__chrom_setup(pl_df_mosdepth, chrom)
        # 1.2 Calculate position change indices
        positions_change_indices = self.__calculate_position_change_idx(chrom)
        # 1.3 Merge regions that have a similar coverage level (median) to get more stable normalization values
        merged_regions = self.__merge_and_get_chrom_metrics(positions_change_indices,chrom)
        # 1.4 Convert the chrom metrics to a Polars DataFrame for further analysis (can be extended to multiple chromosomes and merged later)
        pl_df_region_metrics = self.__convert_chrom_metrics_to_pl_df(merged_regions, chrom)
        # 1.5 Calculate chrom metrics for normalizing the coverage signal
        self.__calculate_chrom_metrics_for_normalizing(pl_df_region_metrics)
        # 2 Normalization
        #df_normalized_coverage = self.__normalize_coverage(chrom)
        #pass
        #return np.array(df_normalized_coverage["normalization"].values)
        # 2. Normalization V2
        df_normalized_coverage_v2 = self.__rolling_median_normalization_coverage_v2(chrom)
        return np.array(df_normalized_coverage_v2["compressed_signal"].values)








