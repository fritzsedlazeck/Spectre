import logging
from spectre.util import logger
import matplotlib.pyplot as plot_engine
from matplotlib import gridspec, pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as ticker
import os

import numpy as np
from spectre.analysis.coverage_stats import CoverageStatistics


class CoveragePlot:
    def __init__(self, as_dev: bool = False):
        logging.getLogger('matplotlib.font_manager').disabled = True
        self.logger = logger.setup_log(__name__, as_dev)
        # the plot
        self.figure = plot_engine.figure(figsize=(8, 4))
        gs = gridspec.GridSpec(1, 1)
        self.main_plot = plot_engine.subplot(gs[0])        # colors
        self.coverage_color = "#67a9cf"
        # legends
        self.main = ""
        self.x_axis = ""
        self.y_axis = ""
        self.file_prefix = "test"
        self.output_directory = "./"

    def plot_coverage(self, current_chromosome: str, coverage: dict[str, list]):
        self.logger.debug("plotting coverage")
        # main plot
        self.main_plot.plot(np.array(coverage["pos"]), np.array(coverage["cov"]), color=self.coverage_color,
                            linewidth='0.5')
        # save and close
        self.figure.savefig(f'{self.output_directory}/{self.file_prefix}-{current_chromosome}.png', dpi=300)
        self.logger.info(f'Plot saved: {self.file_prefix}-{current_chromosome}.png')
        self.figure.clf()


class CNVPlot:
    def __init__(self, as_dev: bool = False):
        self.logger = logger.setup_log(__name__, as_dev)

        # Style and boundary defaults
        self.coverage_color = "#67a9cf"
        self.cnv_color = {"DUP": "#d73027", "DEL": "#1a9850"}
        self.main = ""
        self.x_axis = ""
        self.y_axis = ""
        self.axis_ylim = {"bottom": 0, "top": 6}
        self.file_prefix = "test"
        self.output_directory = "./"

    @staticmethod
    def _millions_formatter(x, pos):
        """Helper to format genomic position ticks cleanly to 'M' (Millions)"""
        if x == 0:
            return '0'
        return f'{x * 1e-6:.0f}M'

    def plot_coverage_cnv(self, current_chromosome: str, stats: CoverageStatistics, coverage: dict[str, list],
            cnv_cand_list: list, bounds=None):
        if stats is None or coverage is None:
            self.logger.error("Both stats and coverage parameters are needed")
            return

        self.logger.debug("plotting coverage + CNV")

        # 1. Dynamically creating the figure context for this call
        # 1. Setup the figure and axes via GridSpec (height ratios 8:1)
        fig = plot_engine.figure(figsize=(16, 10))
        gs = gridspec.GridSpec(2, 1, height_ratios=[8, 1])
        ax_cov = plot_engine.subplot(gs[0])
        ax_cnv = plot_engine.subplot(gs[1])
        ax_cov.sharex(ax_cnv) # Linking x axis


        # 2. Building the main layout
        pos_array = np.array(coverage["pos"])
        cov_array = np.array(coverage["cov"])
        X_start = pos_array[0]
        X_end = pos_array[-1]
        ax_cov.set_xlim(X_start, X_end)

        ax_cov.scatter(x=pos_array, y=cov_array, s=1.0, alpha=0.5, linewidths=0, color='black', rasterized=True)

        # Adjusting the coverage to be at least 6 and if needed bigger
        y_max = max(float(np.nanpercentile(cov_array, 90) + 2),6)
        ax_cov.set_ylim(0, y_max)

        if bounds is not None:
            [del_threshold,cn_neutral, dup_threshold] = bounds if len(bounds) == 3 else [np.nan, np.nan]
            #cov_median = np.nanmedian(cov_array)
            # Threshold lines remain locked to their structural variant values
            ax_cov.axhline(y=dup_threshold, color=self.cnv_color["DUP"], linestyle='--', linewidth=1.5, label='DUP Threshold')
            ax_cov.axhline(y=cn_neutral, color="blue", linestyle='-', linewidth=1.5, label="CN neutral")
            ax_cov.axhline(y=del_threshold, color=self.cnv_color["DEL"], linestyle='-.', linewidth=1.5, label='DEL Threshold')

            ax_cov.legend(
                loc='upper right',
                frameon=False,
                fontsize=10,
                handlelength=2.5
            )


        # Titles & Subtitles
        ax_cov.set_title(f'{self.file_prefix} Coverage and CNV Plot', fontsize=16, fontweight='bold', pad=25)
        ax_cov.text(0.5, 1.015, f'Chromosome: {current_chromosome}', transform=ax_cov.transAxes,
                    fontsize=13, fontstyle='italic', ha='center', va='bottom', color='dimgray')

        ax_cov.set_ylabel('Coverage', fontsize=14)

        # Activate labels and text descriptions on the bottom of the top plot
        ax_cov.tick_params(axis='x', which='both', bottom=True, labelbottom=True, labelsize=11, pad=5)
        ax_cov.set_xlabel('Position', fontsize=14, fontweight='bold', labelpad=10)
        ax_cov.spines['bottom'].set_visible(True)
        ax_cov.xaxis.set_major_formatter(ticker.FuncFormatter(self._millions_formatter))

        ### Adding CNVs in lower plot
        ax_cnv.set_ylim(0, 10)

        self.logger.info(f"CNVs in chromosome: {current_chromosome}")
        if cnv_cand_list is not None:
            for cnv in cnv_cand_list:
                if cnv.type == 'DEL':
                    y_span = (0, 5)
                    y_triangle = 2.5
                    marker_shape = 'v'  # Triangle pointing down
                else:
                    y_span = (5, 5)
                    y_triangle = 7.5
                    marker_shape = '^'  # Triangle pointing up

                width = cnv.end - cnv.start
                current_color = self.cnv_color[cnv.type]

                if width < 1000000:  # Plotting markers for small CNVs
                    # Calculating the center position of the small CNV
                    mid_point = cnv.start + (width / 2)

                    # Plotting the triangle marker
                    ax_cnv.scatter(
                        x=mid_point,
                        y=y_triangle,
                        marker=marker_shape,
                        color=current_color,
                        s=100,  # Adjust size as needed
                        edgecolors='black',  # Gives the triangle a clean outline over the line
                        linewidths=0.5,
                        zorder=3  # Ensures it sits on top of other elements
                    )
                # Plot the standard block for CNVs >= 1MB
                ax_cnv.broken_barh(
                    [(cnv.start, width)],
                    y_span,
                    facecolors=current_color,
                    edgecolor='none'
                )

        # Axis styling rules
        ax_cnv.xaxis.tick_top()
        ax_cnv.tick_params(axis='x', which='both', top=True, labeltop=False, bottom=False, labelbottom=False)
        ax_cnv.spines['top'].set_visible(True)
        ax_cnv.spines['bottom'].set_visible(True)
        ax_cnv.spines['left'].set_visible(True)
        ax_cnv.spines['right'].set_visible(True)
        ax_cnv.set_yticklabels([])

        del_patch = mpatches.Patch(color=self.cnv_color["DEL"], label='Deletion (DEL)')
        dup_patch = mpatches.Patch(color=self.cnv_color["DUP"], label='Duplication (DUP)')

        ax_cnv.legend(
            handles=[del_patch, dup_patch],
            loc='upper center',
            bbox_to_anchor=(0.5, -0.4),
            ncol=2,
            fontsize=11,
            frameon=True,
            facecolor='white',
            edgecolor='lightgray'
        )

        # Call draw() or autoscale briefly to force matplotlib to compute the real linked axis data limits
        ax_cov.relim()
        ax_cov.autoscale_view()

        xmin, xmax = ax_cov.get_xlim()
        label_x = xmax + (xmax - xmin) * 0.01

        # TODO Add lables

        plot_engine.subplots_adjust(left=0.1, right=0.9, top=0.8, bottom=0.15, hspace=0.125)

        # Ensure output directory structures exist
        img_dir = os.path.join(self.output_directory, "img")
        os.makedirs(img_dir, exist_ok=True)

        # Save context
        output_path = os.path.join(img_dir, f'{self.file_prefix}_plot_cnv_{current_chromosome}.png')
        fig.savefig(output_path, dpi=300)
        self.logger.info(f'Plot saved: {output_path}')

        # Burn the figure completely to free memory hooks cleanly
        plot_engine.close(fig)