import json
import gzip
import os
import pandas as pd
from spectre.util import logger


class Breakpoints(object):
    def __init__(self, breakpoints_file, as_dev=False):
        self.as_dev = as_dev
        self.logger = logger.setup_log(__name__, self.as_dev)
        self.breakpoints_file = breakpoints_file
        self.breakpoints = self.load_breakpoints()

    def load_breakpoints(self):
        if os.path.exists(self.breakpoints_file):
            if self.breakpoints_file.endswith(".gz"):
                with gzip.open(self.breakpoints_file, 'rt') as f:
                    return json.load(f)
            else:
                with open(self.breakpoints_file, 'r') as f:
                    return json.load(f)
        else:
            self.logger.error(f"Breakpoints file not found: {self.breakpoints_file}")
            return None

    def correlate_cnvs_with_breakpoints(self, cnv_candidates: dict, bin_size=1000):
        # get matching chromsomes
        cnv_candidates_chroms = list(cnv_candidates.keys())
        breakpoint_chroms = list(self.breakpoints.keys())
        # get matching chromosomes
        matching_chroms = list(set(cnv_candidates_chroms) & set(breakpoint_chroms))
        if len(matching_chroms) < 1:
            self.logger.warning(f"No matching chromosome names found between the Mosdepth data and the SNFJ file.")
            self.logger.warning(f"Check if the chromosome names are consistent between the files.")
            self.logger.warning("Skipping lookup of CNVs with breakpoints!")
        else:
            self.logger.info(f"Matching chromosome names found: {matching_chroms}")
            # filter breakpoints by matching chromosomes
            # Filter only for DEL and DUP data
            matching_breakpoints = {chrom: {bp_type: self.breakpoints[chrom][bp_type] for bp_type in ['DEL', 'DUP','INV','BND','INS']} for
                                    chrom in matching_chroms}
            # Combine the entries for all available matching_breakpoints.keys according to their bp_type
            df_del_breakpoints = pd.DataFrame()
            df_dup_breakpoints = pd.DataFrame()
            for contig, value in matching_breakpoints.items():
                # for del; del, inv, bnd, ins
                del_breakpoints = value["DEL"] + value["INV"] + value["BND"] + value["INS"]
                # for dup; dup, inv, bnd, ins
                dup_breakpoints = value["DUP"] + value["INV"] + value["BND"] + value["INS"]
                df_del_tmp = pd.DataFrame(del_breakpoints)
                df_dup_tmp = pd.DataFrame(dup_breakpoints)
                # append df_del_tmp top df_del_breakpoints
                #df_del_breakpoints = pd.concat([df_del_breakpoints, df_del_tmp])
                #df_dup_breakpoints = pd.concat([df_dup_breakpoints, df_dup_tmp])

                # Melt DELs
                if not df_del_tmp.empty:
                    df_del_tmp = df_del_tmp.melt(
                        id_vars=[col for col in df_del_tmp.columns if col not in ['pos', 'end']],
                        value_vars=['pos', 'end'],
                        var_name='original_col',
                        value_name='bp_coord'
                    ).dropna(subset=['bp_coord'])  # Drop NaNs if some SVs lack an END
                    df_del_breakpoints = pd.concat([df_del_breakpoints, df_del_tmp], ignore_index=True)
                # Melt DUPs
                if not df_dup_tmp.empty:
                    df_dup_tmp = df_dup_tmp.melt(
                        id_vars=[col for col in df_dup_tmp.columns if col not in ['pos', 'end']],
                        value_vars=['pos', 'end'],
                        var_name='original_col',
                        value_name='bp_coord'
                    ).dropna(subset=['bp_coord'])
                    df_dup_breakpoints = pd.concat([df_dup_breakpoints, df_dup_tmp], ignore_index=True)

            def __row_constrains(row, c_start, c_end, offset_value=1000):
                return (row['pos'] >= c_start - offset_value) and (row['pos'] <= c_start + offset_value) and \
                    (row['end'] >= c_end - offset_value) and (row['end'] <= c_end + offset_value)

            offset = 5 * bin_size
            # Look up supporting breakpoint entries at the end and beginning of and candidate and count their encounters
            for chrom, candidates in cnv_candidates.items():
                # Create a pool of breakpoints for the current chromosome
                chrom_del_pool = df_del_breakpoints[
                    df_del_breakpoints['contig'] == chrom] if not df_del_breakpoints.empty else pd.DataFrame()
                chrom_dup_pool = df_dup_breakpoints[
                    df_dup_breakpoints['contig'] == chrom] if not df_dup_breakpoints.empty else pd.DataFrame()
                for candidate in candidates:
                    search_pool = chrom_del_pool if candidate.type == "DEL" else chrom_dup_pool
                    if search_pool.empty:
                        candidate.closest_start_breakpoint = "."
                        candidate.closest_end_breakpoint = "."
                        candidate.sv_support = False
                        continue

                    # Find matches for Start and End independently using the single bp_coord column
                    df_start_breakpoints = search_pool[
                        search_pool['bp_coord'].between(candidate.start - offset, candidate.start + offset)]
                    df_end_breakpoints = search_pool[
                        search_pool['bp_coord'].between(candidate.end - offset, candidate.end + offset)]

                    matching_rows_len = len(df_start_breakpoints) + len(df_end_breakpoints)
                    candidate.sv_support = matching_rows_len > 0

                    # Extract closest start breakpoint
                    if not df_start_breakpoints.empty:
                        # Sort by absolute distance to find the closest single coordinate
                        csb = df_start_breakpoints.iloc[
                            (df_start_breakpoints['bp_coord'] - candidate.start).abs().argsort()[:1]]
                        dist = int(csb['bp_coord'].iloc[0]) - candidate.start
                        candidate.closest_start_breakpoint = f"{csb['svtype'].iloc[0]}|{csb['id'].iloc[0]}|{dist}"
                    else:
                        candidate.closest_start_breakpoint = "."

                    # Extract closest end breakpoint
                    if not df_end_breakpoints.empty:
                        ceb = df_end_breakpoints.iloc[
                            (df_end_breakpoints['bp_coord'] - candidate.end).abs().argsort()[:1]]
                        dist = int(ceb['bp_coord'].iloc[0]) - candidate.end
                        candidate.closest_end_breakpoint = f"{ceb['svtype'].iloc[0]}|{ceb['id'].iloc[0]}|{dist}"
                    else:
                        candidate.closest_end_breakpoint = "."

                    ## filter the breakpoints based on svlen and svtype
                    #df_start_breakpoints = pd.DataFrame()
                    #df_end_breakpoints = pd.DataFrame()
                    #if candidate.type == "DEL":
                    #    df_start_breakpoints = df_del_breakpoints[
                    #        ((df_del_breakpoints['contig'] == chrom)) &
                    #        ((df_del_breakpoints['pos'] >= candidate.start - offset) & (df_del_breakpoints['pos'] <= candidate.start + offset))
                    #    ]
                    #    df_end_breakpoints = df_del_breakpoints[
                    #        ((df_del_breakpoints['contig'] == chrom)) &
                    #        ((df_del_breakpoints['end'] >= candidate.end - offset) & (df_del_breakpoints['end'] <= candidate.end + offset))
                    #    ]
                    #else:
                    #    df_start_breakpoints = df_dup_breakpoints[
                    #        ((df_dup_breakpoints['contig'] == chrom)) &
                    #        ((df_dup_breakpoints['pos'] >= candidate.start - offset) & (df_dup_breakpoints['pos'] <= candidate.start + offset))
                    #    ]
                    #    df_end_breakpoints = df_dup_breakpoints[
                    #        ((df_dup_breakpoints['contig'] == chrom)) &
                    #        ((df_dup_breakpoints['end'] >= candidate.end - offset) & (df_dup_breakpoints['end'] <= candidate.end + offset))
                    #    ]
                    ## Restrict the breakpoints to the chromosome of the candidate
                    ##df_tmp_breakpoints = df_tmp_breakpoints[df_tmp_breakpoints['contig'] == chrom]
                    ## Calculate the number of breakpoints that are within a offset range of start and end of the candidate
                    #matching_rows_len = len(df_start_breakpoints) + len(df_end_breakpoints)
                    ## Calculate the number of breakpoints that are within a offset range of start and end of the candidate
                    #matching_rows_len = len(df_start_breakpoints) + len(df_end_breakpoints)
                    ## Closest breakpoint to start and end of the candidate
                    #if not df_start_breakpoints.empty:
                    #    # csb = closest_start_breakpoint
                    #    csb = df_start_breakpoints.iloc[(df_start_breakpoints['pos'] - candidate.start).abs().argsort()[:1]]
                    #    # csb string: VAR|ID|Distance
                    #    candidate.closest_start_breakpoint = f"{csb['svtype'].iloc[0]}|{csb['id'].iloc[0]}|{int(csb['pos'].iloc[0]) - candidate.start}"
                    #else:
                    #    candidate.closest_start_breakpoint = "."
                    #
                    #if not df_end_breakpoints.empty:
                    #    closest_end_breakpoint = df_end_breakpoints.iloc[(df_end_breakpoints['end'] - candidate.end).abs().argsort()[:1]]
                    #    candidate.closest_end_breakpoint = f"{closest_end_breakpoint['svtype'].iloc[0]}|{closest_end_breakpoint['id'].iloc[0]}|{int(closest_end_breakpoint['end'].iloc[0]) - candidate.end}"
                    #else:
                    #    candidate.closest_end_breakpoint = "."
                    #candidate.sv_support = False if matching_rows_len == 0 else True
