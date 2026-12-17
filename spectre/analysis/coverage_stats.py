import numpy as np
from numpy.typing import NDArray


class CoverageStatistics(object):
    # should have "get" and "set" func but just use them directly
    def __init__(self):
        # {"average": np.NaN, "std_dev": np.NaN, "min": np.NaN, "max": np.NaN}
        # Stats
        self.chromosome_len = 0
        self.chromosome_name = ""
        self.average = np.nan
        self.std_dev = np.nan
        self.min = np.nan
        self.max = np.nan
        self.median = np.nan
        self.genome_wide_median = np.nan
        self.genome_wide_mean = np.nan
        self.coverage_overwrite = np.nan
        self.empty = True
        self.ploidy = np.nan

    def __repr__(self):
        return f'Statistics of chromosome {self.chromosome_name}' \
               f'  chromosome length:     {self.chromosome_len}\n' \
               f'  average coverage:      {self.average}\n' \
               f'  median coverage:       {self.median}\n' \
               f'  standard deviation:    {np.round(self.std_dev, 3)}\n' \
               f'  min, max coverage:     {np.round(self.min, 3)}, {np.round(self.max, 3)}\n' \
               f'  ploidy:                {self.ploidy}\n' \
               f'  genome wide median coverage: {self.genome_wide_median}\n' \
               f'  genome wide mean coverage:   {self.genome_wide_mean}\n' \
               f'  coverage overwrite:          {self.coverage_overwrite}'



class CoverageData(object):
    # should have "get" and "set" func but just use them directly
    def __init__(self):
        # raw data
        self.contig = ""
        self.coverage_raw: NDArray
        self.positions: NDArray
        self.normalized_cov: NDArray
        self.normalized_cov_ploidy: NDArray
        self.empty = True

    def __repr__(self):
        return f'Contirg: {self.contig}\n' \
               f'  Coverage raw:  {self.coverage_raw}\n' \
               f'  Positions:     {self.positions}\n' \
               f'  Coverage norm: {self.normalized_cov}\n' \
               f'  Coverage norm ploidy: {self.normalized_cov_ploidy}\n' \
               f'  Empty: {self.empty}\n'


class CoverageStatisticsGenome(object):
    # should have "get" and "set" func but just use them directly
    def __init__(self):
        self.median = np.nan
        self.average = np.nan
        self.std_dev = np.nan
        self.quantile025 = np.nan
        self.quantile05 = np.nan
        self.quantile10 = np.nan
        self.quantile90 = np.nan
        self.quantile15 = np.nan
        self.quantile85 = np.nan
        self.quantile25 = np.nan
        self.quantile75 = np.nan
        self.quantile95 = np.nan
        self.quantile975 = np.nan
        self.min = np.nan
        self.max = np.nan
        self.ploidy = np.nan
        self.has_been_initialized = False

    def __repr__(self):
        return f'Genome-wide statistics:' \
               f'  median coverage:       {self.median}\n' \
               f'  average coverage:      {self.average}\n' \
               f'  standard deviation:    {np.round(self.std_dev, 3)}\n' \
               f'  min, max coverage:     {self.min}, {self.max}\n' \
               f'  quantiles (10,90):     {self.quantile10}, {self.quantile90}\n' \
               f'  ploidy:                {self.ploidy}\n'

    def set_values(self, median, average, stdev, q025, q05, q10, q90, q15, q85,q25,q75, q95, q975, minv, maxv, ploidy):
        self.median = median
        self.average = average
        self.std_dev = stdev
        self.quantile025 = q025
        self.quantile05 = q05
        self.quantile10 = q10
        self.quantile90 = q90
        self.quantile15 = q15
        self.quantile85 = q85
        self.quantile25 = q25
        self.quantile75 = q75
        self.quantile95 = q95
        self.quantile975 = q975
        self.min = minv
        self.max = maxv
        self.ploidy = ploidy

