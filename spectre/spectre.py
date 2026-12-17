#!/usr/bin/env python3
import os
import sys
import time

sys.dont_write_bytecode = True
import argparse
import pysam

from builtins import float
from spectre.util import logger
from spectre.util.term_colors import TermColors
from spectre.util.fileUtil import FileUtil
from spectre.spectreCNV import SpectreCNV
from spectre.spectreCNVPopulation import SpectrePopulation
from spectre.util.metadata.metadataCollector import FastaRef
from multiprocessing import Pool
from spectre.config import *


def outside_spectre_worker(si: dict):
    worker = SpectreCNV(spectre_version=si["version"],spectre_args=si["spectre_args"], mdr_file_path=si["mdr_file_path"],
                        coverage_filepath=si["coverage_filepath"], sample_id=si["sample_id"],
                        genome_info=si["genome_info"], debug_dir=si["debug_dir"], spectre_command=si["spectre_command"])
    worker.spectre_version = si["version"]
    worker.spectre_command = si["spectre_command"]
    worker.cnv_call()
    return worker.cnv_analysis.intermediate_candidates_file_location


class Spectre:
    def __init__(self, as_dev=False):
        # version
        self.version = "1.0.0"
        # get a custom logger & set the logging level
        self.logger = logger.setup_log(__name__, as_dev)

        self.debug_dir = ""
        # for spectre cnv caller
        self.spectre_args = SpectreCallParam()
        self.sample_dir_list = []
        # for metadata/removeNs
        self.metadata_args = SpectreMetadataParam()
        # metadata from reference genome (Ns)
        self.mdr_file_path = ""
        # metadata from reference genome for VCF
        self.genome = dict()
        # for benchmark
        self.benchmark = {
            "1": 1
        }
        # for population mode
        self.population_args = SpectrePopulationMode()
        # Command string
        self.command = ""

    def display_version(self):
        self.logger.info(f'{TermColors.bold}Spectre version: {TermColors.Fg.blue}{self.version}{TermColors.reset}')

    def display_parameters(self):
        self.logger.info(f'CMD: {" ".join(sys.argv)}')

    def make_genome_info(self):
        if not os.path.exists(self.spectre_args.reference):
            self.logger.error(f"Reference genome file {self.spectre_args.reference} does not exist")
            exit(1)

        pysam_genome = pysam.FastaFile(self.spectre_args.reference)
        genome_info = {"chromosomes": [], "chr_lengths": {}}
        for chr_name, chr_len in zip(pysam_genome.references, pysam_genome.lengths):
            if chr_len >= self.spectre_args.min_chr_len:
                genome_info["chr_lengths"][chr_name] = chr_len
                genome_info["chromosomes"].append(chr_name)
            else:
                self.logger.warning(f"Chromosome {chr_name} with {chr_len} bp is too short (min. {self.spectre_args.min_chr_len} bp) and will be ignored.")
        pysam_genome.close()
        self.logger.debug(f'genome: {genome_info["chromosomes"]}')
        self.genome = genome_info

    def extact_metadata_from_reference(self) -> str:
        """
        First step of Spectre, extract metadata from reference genome if no .mdr file was provided
        :return: path to the metadata file (optional)
        """
        # ----------- Metadata extraction from ref file  -----------
        self.metadata_args.out_dir = os.path.abspath(os.path.expanduser(self.metadata_args.out_dir))

        # Extract regions with Ns
        fasta_metadata = FastaRef(metadata_args=self.metadata_args)
        self.logger.info("Evaluate if a new .mdr file needs to be created")

        # Determine if a mdr file was given if not create one in the output directory
        mdr_file_path = self.metadata_args.metadata_filename if not self.metadata_args.call_from_console \
            else f'{self.metadata_args.out_dir}/{self.metadata_args.metadata_filename}'
        # metadata parameter given?
        if mdr_file_path != "":
            mdr_file_path = os.path.abspath(os.path.expanduser(mdr_file_path))
        else:
            self.logger.info("Looking for default metadata.mdr in output directory")
            mdr_file_path = os.path.abspath(os.path.expanduser(f'{self.metadata_args.out_dir}/metadata.mdr'))

        # Check if mdr file exists
        if not os.path.exists(mdr_file_path):
            self.logger.info(f'No metadata file found! Creating a new one.')
            self.logger.info(f'Extracting metadata from {self.metadata_args.reference}')
            fasta_metadata.get_n_regions(out_file_name=mdr_file_path)
        else:
            self.logger.info(f'Using existing metadata file {self.metadata_args.metadata_filename}')
        return mdr_file_path

    def check_provided_files(self):
        # Using mandatory files for checking by default
        files_for_for_checking = [self.spectre_args.reference,
                                  self.spectre_args.metadata_filename,
                                  self.spectre_args.black_list]
        # Optional files
        if self.spectre_args.snv != "":
            files_for_for_checking.append(self.spectre_args.snv)
        if self.spectre_args.snfj != "":
            files_for_for_checking.append(self.spectre_args.snfj)
        if self.spectre_args.coverage_dir:
            for coverage_file in self.spectre_args.coverage_dir:
                files_for_for_checking.append(coverage_file)
        file_check = FileUtil(as_dev=self.spectre_args.as_dev)

        fc = file_check.check_multiple_files_exist(files_for_for_checking)
        if fc > 0:
            self.logger.error(f"{fc} file(s) do not exist! Please check the provided filepaths and try again!")
            sys.exit(1)

    def spectre_exe(self):
        # Parameters
        self.display_version()
        self.display_parameters()
        self.logger.info("Starting ...")

        self.spectre_args.out_dir = os.path.abspath(os.path.expanduser(self.spectre_args.out_dir))
        self.spectre_args.reference = os.path.abspath(os.path.expanduser(self.spectre_args.reference))

        self.check_provided_files()

        self.make_genome_info()  # genome information
        # Update metadata parameters as we have init them
        # It is done here in case we need population mode not re-write the file n times
        # same for genome
        self.metadata_args.set_params_from_spectre(self.spectre_args)
        self.mdr_file_path = self.extact_metadata_from_reference()
        # set the only chromosomes list to be used
        if len(self.spectre_args.only_chr_list) < 1:
            self.spectre_args.only_chr_list = self.genome["chromosomes"]
        # set the ploidy for each chromosome
        self.genome["chr_ploidy"] = dict([(x, self.spectre_args.ploidy) for x in self.genome["chromosomes"]])
        if self.spectre_args.ploidy_chr_list != "":
            for ploid_chr in self.spectre_args.ploidy_chr_list.split(","):
                # check if key value-pair is correct
                if ":" not in ploid_chr:
                    self.logger.error(f"Wrong format for ploidy_chr parameter.")
                    self.logger.error(f"You provided {self.spectre_args.ploidy_chr_list}")
                    self.logger.error(f"Please use something like this: --ploidy-chr chr1:2,chr2:2,chrX:1,...")
                    sys.exit(1)
                chr_name, ploidy = ploid_chr.split(":")
                # check if chromosome is in reference genome if missing it will be added
                if chr_name not in self.genome["chr_ploidy"].keys():
                    self.logger.error(f"Reference genome contains only: {', '.join(self.genome['chromosomes'])}")
                    self.logger.error(f"Chromosome '{chr_name}' not found in reference genome!")
                    self.logger.error(f"The provided ploidy_chr must match the reference genome chromosomes names!")
                    exit(1)

                self.genome["chr_ploidy"][chr_name] = int(ploidy)

        # Setting up directories
        if not os.path.exists(self.spectre_args.out_dir):
            os.makedirs(self.spectre_args.out_dir)
        # tmp dir
        if not os.path.exists(f'{self.spectre_args.out_dir}/tmp'):
            os.makedirs(f'{self.spectre_args.out_dir}/tmp')

        # directory for cnv plots
        if not os.path.exists(f'{self.spectre_args.out_dir}/img'):
            os.makedirs(f'{self.spectre_args.out_dir}/img')

        if self.spectre_args.as_dev:
            self.debug_dir = f"{self.spectre_args.out_dir}/debug"
            if not os.path.exists(self.debug_dir):
                os.makedirs(self.debug_dir)
        else:
            self.debug_dir = self.spectre_args.out_dir

        self.spectre_args.debug_dir = self.debug_dir

        # Split for pop and single
        spectre_instructions = []
        for sample_id, coverage_dir in zip(self.spectre_args.sample_id, self.spectre_args.coverage_dir):
            coverage_dir = os.path.abspath(os.path.expanduser(coverage_dir))
            instructions = {"version": self.version,
                            "spectre_args": self.spectre_args, "coverage_filepath": self.spectre_args.coverage_dir[0],
                            "sample_id": sample_id,
                            "mdr_file_path": self.mdr_file_path, "genome_info": self.genome.copy(),
                            "debug_dir": self.debug_dir, "logger": self.logger, "spectre_command": self.command
                            }
            spectre_instructions.append(instructions.copy())

        if self.spectre_args.run_population_mode:
            # Preparing spectre instructions for multiprocess
            spectre_instructions = []
            for sample_id, coverage_dir in zip(self.spectre_args.sample_id, self.spectre_args.coverage_dir):
                coverage_dir = os.path.abspath(os.path.expanduser(coverage_dir))
                instructions = {"version": self.version,
                                "spectre_args": self.spectre_args, "coverage_filepath": coverage_dir,
                                "sample_id": sample_id,
                                "mdr_file_path": self.mdr_file_path, "genome_info": self.genome.copy(),
                                "debug_dir": self.debug_dir, "logger": self.logger, "spectre_command": self.command
                                }
                spectre_instructions.append(instructions.copy())

            # Distribute Samples over cores/threads
            with Pool(processes=self.spectre_args.threads) as pool:
                results = pool.map(outside_spectre_worker, tuple(spectre_instructions))
            intermediate_file_paths = [x for x in results]

            if self.spectre_args.run_population_mode and len(intermediate_file_paths) > 1:
                self.population_exe("population_file", intermediate_file_paths, self.spectre_args.out_dir,
                                    self.spectre_args.reference, self.spectre_args.as_dev)
        else:
            instruction_0 = spectre_instructions[0]
            if len(spectre_instructions) > 1:
                self.logger.warning("You provided multiple samples but did not activate the population mode!")
                self.logger.warning(f"Calling CNVs ONLY for sample: {instruction_0['sample_id']}")

            spectre_main = SpectreCNV(spectre_version=instruction_0["version"],spectre_args=instruction_0["spectre_args"],
                                      mdr_file_path=instruction_0["mdr_file_path"],
                                      coverage_filepath=instruction_0["coverage_filepath"],
                                      sample_id=instruction_0["sample_id"],
                                      genome_info=instruction_0["genome_info"], debug_dir=instruction_0["debug_dir"],
                                      spectre_command=instruction_0["spectre_command"])
            #spectre_main.spectre_version = instruction_0["version"]
            #if self.spectre_args.cancer:
            #    spectre_main.cnv_loh_cancer()
            #else:
            spectre_main.cnv_call()
        self.logger.info(f"{TermColors.bold}Spectre finished{TermColors.reset}")
        # sys.exit(0)

    def population_exe(self, population_sample_name="", population_intermediate_files=None, outputdir="", reference="",
                       disable_quality_filter=False, as_dev=False):
        self.logger.info("Starting Spectre population mode")
        # Adjusting parameters
        sample_ids = self.population_args.sample_id if population_sample_name == "" else population_sample_name
        reciprocal_overlap = self.population_args.reciprocal_overlap
        population_paths = self.population_args.candidates if not population_intermediate_files else population_intermediate_files
        output_dir = os.path.abspath(os.path.expanduser(self.population_args.out_dir)) if outputdir == "" else outputdir
        as_dev = self.population_args.as_dev if not as_dev else as_dev
        disable_quality_filter = self.population_args.disable_quality_filter if not disable_quality_filter else disable_quality_filter
        reference = self.population_args.reference if not reference else reference
        snfj_only = self.population_args.snfj_only

        self.logger.info(f"Population mode: Loaded samples {population_paths}")
        self.logger.info(f"Version: {self.version}")
        # Directory setup
        if not os.path.exists(output_dir):
            os.makedirs(output_dir)

        if as_dev:
            debug_dir = f"{output_dir}/debug"
            if not os.path.exists(debug_dir):
                os.makedirs(debug_dir)

        # Population mode setup
        __spectre_population_worker = SpectrePopulation(sample_id=sample_ids,
                                                        output_dir=output_dir,
                                                        reciprocal_overlap=reciprocal_overlap,
                                                        discard_quality_control=disable_quality_filter,
                                                        genome_info=self.genome, snfj_only=snfj_only, as_dev=as_dev )
        __spectre_population_worker.spectre_command = self.command
        __spectre_population_worker.spectre_version = self.version
        __spectre_population_worker.load_files(population_paths)  # Loading files for population mode
        __spectre_population_worker.cnv_call_population()  # Starting the population CNV calculations


# Arguments
def get_arguments():
    spectre_help = f"""spectre {TermColors.bold}{TermColors.Fg.green}<command>{TermColors.reset} {TermColors.Fg.orange}[<args>]{TermColors.reset}
    Spectre:
        {TermColors.bold}{TermColors.Fg.green}CNVCaller:{TermColors.reset}
            {TermColors.Fg.orange}[Required]{TermColors.reset}
                --coverage     Path to the coverage file from Mosdepth output. Expects the following files:
                                   <prefix>.regions.bed.gz
                                   <prefix>.regions.bed.gz.csi/tbi
                               Can be one or more paths. However, providing multiple samples is only intended to
                               work with the --population flag. Example:
                                    --coverage /path/md1.regions.gz /path/md2.regions.gz
                --sample-id    Sample name/ID. Can be one or more ID. However, providing multiple sample ids is only
                               intended to work with the --population flag. Example:
                                    --sample-id id1 id2
                --output-dir   Output directory
                --reference    Reference sequence used for mapping (for N removal)
                
            {TermColors.Fg.orange}[Conditional]{TermColors.reset}
                --snv          Path to the VCF file containing the SNV for the same sample CNV want to be called (Required)
                --no-snv-file  If provided --snv requirement will be disabled 
            
            {TermColors.Fg.orange}[Optional, if missing it will be created]{TermColors.reset}
                --metadata     Metadata file for Ns removal (this will speed up Spectre massively if provided)
                --n-size       Required amount_percent of consecutive Ns to be considered an NRegion 
                               in the reference sequence (Default = 5)

            {TermColors.Fg.orange}[Optional]{TermColors.reset}
                --blacklist    Blacklist in bed format for sites that will be ignored (Default = "")
                --only-chr     Comma separated list of chromosomes to use (e.g. chr1,chr2,chr3)
                --ploidy       Set the ploidy for the analysis, useful for sex chromosomes (Default = 2)
                --ploidy-chr   Comma separated list of key:value-pairs for individual chromosome ploidy control
                               (e.g. chrX:2,chrY:1) If chromosome is not specified, the default ploidy will be used.
                --snfj         Breakpoints from from Sniffle which has been converted from the SNF to the SNFJ format.
                               SNFJ files can be generated using the program snf2json.
                --snfj-only    Reports only CNVs which are supported by SNFJ data. (Requires --snfj to be set!)
                --min-cnv-len  Minimum length of CNV (Default 100kb)
                --min-chr-len  Minimum length of chromosome to be included in the analysis (Default = 1Mbp)
                --sample-coverage-overwrite     Overwrites the calculated sample coverage, which is used to normalize
                                                the coverage. e.g. a value of 30 equals to 30X coverage.
                --population   Runs the population mode on all provided samples. It will apply all the provided
                               configurations as well as the default population mode values to all samples.
                --threads      Amount of threads (This will boost performance if multiple samples are provided)
                
        {TermColors.bold}{TermColors.Fg.green}RemoveNs:{TermColors.reset}
            {TermColors.Fg.orange}[Required]{TermColors.reset}
                --reference    Reference genome used for mapping
                --output-dir   Output dir
                --output-file  Output file for results
            {TermColors.Fg.orange}[Optional]{TermColors.reset}
                --n-size       Required amount_percent of consecutive Ns to be considered an NRegion 
                               in the reference sequence (Default = 5)
                --save-only    Will only save the metadata file and not show the results on screen (Default = False)

       {TermColors.bold}{TermColors.Fg.green} Population:{TermColors.reset}
            {TermColors.Fg.orange}[Required]{TermColors.reset}
                --candidates   At least 2 .spc sample files which should be used in the population mode.
                               (e.g. sample1.spc sample2.spc)
                --sample-id    The name of the sample-id will be added accordingly at the output.
                               (e.g. population_mode_<sample-id>.vcf.gz)
                --output-dir   Path of the output directory
            {TermColors.Fg.orange}[Optional]{TermColors.reset}
                --reference    Reference sequence
                --reciprocal-overlap        Minimum reciprocal overlap for supporting variants (CNV or LOH) [0.0 - 1.0] 
                                            (Default = 0.8)
                --disable-quality-filter    Disables the quality filter for the population mode. Spectre will also
                                            search for supporting CNVs in the .SPC files, which have not been reported
                                            as final CNVs in the VCF and BED file.
                --snfj-only    Reports only CNVs which are supported by SNFJ data.
        {TermColors.bold}{TermColors.Fg.green}Version:{TermColors.reset}
            version    Shows current version/build
    """
    parser = argparse.ArgumentParser(
        description="Spectre CNV caller",
        usage=spectre_help
    )
    subparsers = parser.add_subparsers(help=spectre_help, dest="command")

    # ############################################################################################ #
    # Version
    version_help = "Gives the version number"
    subparser_version = subparsers.add_parser("version", help=version_help)
    subparser_version.add_argument('-0', '--0', action='store_true', required=False, dest='_0', default=False, help='')

    # ############################################################################################ #
    # CNV caller
    cnv_caller_help = "..."
    subparser_cnv_caller = subparsers.add_parser("CNVCaller", help=cnv_caller_help)
    # Required
    # subparser_cnv_caller.add_argument('-b', '--bin-size', type=int, required=True, dest='bin_size', default=500,
    #                                   help='..., default = 1kb')
    subparser_cnv_caller.add_argument('-c', '--coverage', type=str, required=True, dest='coverage_dir', default="",
                                      help='..., default = None', nargs='+')
    subparser_cnv_caller.add_argument('-s', '--sample-id', type=str, required=True, dest='sample_id', default="",
                                      help='..., default = None', nargs='+')
    subparser_cnv_caller.add_argument('-d', '--output-dir', type=str, required=True, dest='output_dir', default=".",
                                      help='..., default = None')
    subparser_cnv_caller.add_argument('-r', '--reference', type=str, required=True, dest='reference', default="",
                                      help='..., default = None')
    # Optional, if missing will be created
    subparser_cnv_caller.add_argument('-m', '--metadata', type=str, required=False, dest='metadata_filename',
                                      default="",
                                      help='..., default = None')
    # Semi Optional - later logic determines if required
    subparser_cnv_caller.add_argument('-v', '--snv', type=str, required=False, dest='snv_file', default="",
                                      help='...')
    # makes SNV mandatory if not --no-snv is not provided
    subparser_cnv_caller.add_argument('-ns', '--no-snv-file', required=False, action='store_true', dest='no_snv_file',
                                      default=False, help='...')
    # Optional
    subparser_cnv_caller.add_argument('-sj', '--snfj', type=str, required=False, dest='snfj_file', default="",
                                      help='...')
    subparser_cnv_caller.add_argument('-sjo', '--snfj-only', action='store_true', required=False, dest='snfj_only', default=False,
                                      help='...')
    subparser_cnv_caller.add_argument('-l', '--blacklist', type=str, required=False, dest='black_list_file',
                                      default="",
                                      help='...')
    subparser_cnv_caller.add_argument('-o', '--only-chr', type=str, required=False, dest='only_chr_list', default="",
                                      help='...')
    subparser_cnv_caller.add_argument('-p', '--ploidy', type=int, required=False, dest='ploidy', default=2,
                                      help='..., default = 2')
    subparser_cnv_caller.add_argument('-pc', '--ploidy-chr', type=str, required=False, dest='ploidy_chr', default="",
                                      help='..., default = ""')
    subparser_cnv_caller.add_argument('-n', '--n-size', type=int, required=False, dest='n_size', default=5,
                                      help='..., default = 5')
    subparser_cnv_caller.add_argument('-mcl', '--min-cnv-len', type=int, required=False, dest='min_cnv_len',
                                      default=25000, help='..., default = 25000')
    subparser_cnv_caller.add_argument('-mchl', '--min-chr-len', type=int, required=False, dest='min_chr_len',
                                      default=1000000, help='..., default = 1Mbp')
    subparser_cnv_caller.add_argument('-t', '--threads', type=int, required=False, dest='threads', default=1,
                                      help='..., default = 1')
    subparser_cnv_caller.add_argument('-i', '--population', action='store_true', required=False,
                                      dest='run_population_mode', default=False, help='...s, default = False')

    subparser_cnv_caller.add_argument('-sco', '--sample-coverage-overwrite', type=float, required=False,
                                      dest='sample_coverage_overwrite',
                                      default=None, help='..., numerical values of the average coverage e.g 30=30X')
    #subparser_cnv_caller.add_argument('-dmc', '--disable-max-coverage', action='store_true', required=False,
    #                                  dest='disable_max_coverage', default=False, help='...s, default = False')

    #subparser_cnv_caller.add_argument('-a', '--cancer', action='store_true', required=False, dest='is_cancer',
    #                                  default=False, help='..., default = False')
    subparser_cnv_caller.add_argument('-qcna', '--qc-noise-allow', type=float, required=False,
                                      dest='qc_noise_allow', default=0.5, help='..., float. default = 0.5')


    # Loh
    #subparser_cnv_caller.add_argument('-lohkb', '--loh-min-snv-perkb', type=int, required=False, default=10,
    #                                  dest='loh_min_snv_perkb', help='default = 10')
    #subparser_cnv_caller.add_argument('-lohsnv', '--loh-min-snv-total', type=int, required=False, default=1000,
    #                                  dest='loh_min_snv_total', help='default = 1000')
    #subparser_cnv_caller.add_argument('-lohsize', '--loh-min-region-size', type=float, required=False,
    #                                  default=1000000.0,
    #                                  dest='loh_min_region_size', help='default = 1Mb')
    #subparser_cnv_caller.add_argument('-lohonly', '--loh-only', action='store_true', required=False, default=False,
    #                                  dest='loh_only', help='Skips CNV calling, only outputs LOH')
    subparser_cnv_caller.add_argument('-cn', '--cn-neutral', type=float, required=False, default=0.0,
                                      dest='cn_neutral', help='Overwithe the CN neutral value')
    #subparser_cnv_caller.add_argument('-tp', '--tumor-purity', type=float, required=False, default=1.0,
    #                                  dest='tumor_purity', help='Purity of the tumor sample (cancer), Default is 1.0')
    #subparser_cnv_caller.add_argument('-tn', '--cancer', type=str, required=False, dest='cancer', default="",
    #                                  help='..., default = False')
    #subparser_cnv_caller.add_argument('-tnc', '--cancer-cov', type=str, required=False, dest='cancer_coverage_file',
    #                                  default="", help='path to the tumor coverage.bed.gz file')
    #subparser_cnv_caller.add_argument('-tns', '--cancer-snv', type=str, required=False, dest='cancer_snv_file',
    #                                  default="", help='path to the tumor snp.vcf.gz file')

    # Dev
    subparser_cnv_caller.add_argument('-0', '--dev', action='store_true', required=False, dest='as_dev', default=False,
                                      help='dev, default = False')
    subparser_cnv_caller.add_argument('-01', '--dev-max-std-outlier-rm', type=int, required=False,
                                      dest='max_std_outlier_rm', default=5, help='..., default = 5')
    subparser_cnv_caller.add_argument('-02', '--mosdepth-cov-genome-chr-diff', type=float, required=False,
                                      dest='mosdepth_cov_genome_chr_diff', default=0.10, help='..., default = 0.10')
    subparser_cnv_caller.add_argument('-03', '--lower-2n-threshold', type=float, required=False,
                                      dest='lower_2n_threshold', default=1.5, help='..., default = 2.5')
    subparser_cnv_caller.add_argument('-04', '--upper-2n-threshold', type=float, required=False,
                                      dest='upper_2n_threshold', default=2.5, help='..., default = 2.5')
    subparser_cnv_caller.add_argument('-05', '--cov-diff-threshold', type=float, required=False,
                                      dest='cov_diff_threshold', default=1.0, help='..., default = 0.80')
    subparser_cnv_caller.add_argument('-06', '--dist-proportion', type=float, required=False, dest='dist_proportion',
                                      default=0.25, help='..., default = 0.25')
    # subparser_cnv_caller.add_argument('-07', '--candidate-final-threshold', type=int, required=False,
    #                                   dest='candidate_final_threshold', default=100000,
    #                                   help='..., default = 100000')  # 100kb

    # ############################################################################################ #
    # Metadata to remove Ns
    metadata_help = "..."
    subparser_metadata = subparsers.add_parser("RemoveNs", help=metadata_help)
    # Required
    subparser_metadata.add_argument('-r', '--reference', type=str, required=True, dest='reference', default="",
                                    help='..., default = None')
    subparser_metadata.add_argument('-d', '--output-dir', type=str, required=True, dest='output_dir', default="",
                                    help='..., default = None')
    subparser_metadata.add_argument('-f', '--output-file', type=str, required=True, dest='metadata_filename',
                                    default="",
                                    help='..., default = None')
    # Optional
    subparser_metadata.add_argument('-n', '--n-size', type=int, required=False, dest='n_size', default=5,
                                    help='..., default = 5')
    subparser_metadata.add_argument('-s', '--save-only', action='store_true', required=False, dest='save_only',
                                    default=False, help='save_only, default = False')
    # Dev
    subparser_metadata.add_argument('-0', '--dev', action='store_true', required=False, dest='as_dev', default=False,
                                    help='dev, default = False')

    # ############################################################################################ #
    # Population mode
    cnv_population_help = "..."
    subparser_cnv_population = subparsers.add_parser("Population", help=cnv_population_help)
    # Required
    subparser_cnv_population.add_argument('-c', '--candidates', type=str, required=True, dest='population_candidates',
                                          default="", help='..., default = None', nargs='+')
    subparser_cnv_population.add_argument('-s', '--sample-id', type=str, required=True, dest='sample_id', default="",
                                          help='..., default = None')
    subparser_cnv_population.add_argument('-d', '--output-dir', type=str, required=True, dest='output_dir', default=".",
                                          help='..., default = None')

    subparser_cnv_population.add_argument('-0', '--dev', action='store_true', required=False, dest='as_dev',
                                          default=False, help='dev, default = False')
    # Optional
    subparser_cnv_population.add_argument('-r', '--reference', type=str, required=False, dest='reference', default="",
                                          help='..., default = None')
    subparser_cnv_population.add_argument('-ro', '--reciprocal-overlap', type=float, required=False,
                                          dest='reciprocal_overlap', default=0.8, help='..., default = 0.8')
    subparser_cnv_population.add_argument('-sjo', '--snfj-only', action='store_true', required=False, dest='snfj_only',
                                          default=False, help='...')

    subparser_cnv_population.add_argument('-dqf', '--disable-quality-filter', action='store_true', required=False,
                                          dest='disable_quality_filter', default=False,help='..., default = False')

    # ############################################################################################ #
    # Dev
    dev_help = "..."
    subparser_dev = subparsers.add_parser("dev", help=dev_help)

    # ############################################################################################ #
    args = parser.parse_args()
    return args, spectre_help


def main():
    spectre_args, spectre_help = get_arguments()
    command = spectre_args.command
    try:
        run_as_dev = spectre_args.as_dev
    except AttributeError:
        run_as_dev = False
    # no command provided
    if len(sys.argv) < 2:
        print(spectre_help)
        sys.exit(1)
    # logger init
    main_logger = logger.setup_log(__name__, run_as_dev)
    # print Spectre input arguments
    print(f"\n{spectre_logo}")
    main_logger.info(f'{TermColors.bold}{TermColors.Fg.orange}{TermColors.Bg.black}Debug output is enabled' \
                     f'{TermColors.reset}')
    spectre_run = Spectre(run_as_dev)
    spectre_run.command = ' '.join(sys.argv[1:])
    # add timer
    start_time = time.time()
    if command == "CNVCaller":
        # ARGS:  bin_size, coverage_file_bed, sample_id, output_dir, reference="", metadata="", ...
        if spectre_args.snv_file == "" and not spectre_args.no_snv_file:
            main_logger.error(f"No SNV file provided! (We recommend using one)")
            main_logger.error(f"If you dont want to use SNVs add: {TermColors.bold}{TermColors.Fg.blue}--no-snv-file{TermColors.reset}")
            sys.exit(1)
        spectre_run.spectre_args.set_params_from_args(spectre_args)
        spectre_run.spectre_exe()
    elif command == "RemoveNs":
        # ARGS:  reference_fas, output_dir, meta_data_report, threshold=5
        metadata_call_from_console = True
        spectre_run.metadata_args.set_params_from_args(spectre_args, metadata_call_from_console)
        spectre_run.extact_metadata_from_reference()
        # spectre_run.meta_data_extraction()
    elif command == "Population":
        main_logger.error("at least two candidates are required") if len(spectre_args.population_candidates) < 2 else ""
        spectre_run.population_args.set_params_from_args(spectre_args)
        spectre_run.population_exe()
    elif command == "version":
        spectre_run.display_version()
    else:
        print(spectre_help)
        pass
    end_time = time.time() - start_time
    main_logger.info(f"Execution time: {end_time:.2f} seconds")
    sys.exit(0)



spectre_logo80 = f"""
        @@@                                     @@@#+=----=+#@@@                    
        @.   .:+%@@@                       @@=.                   =@@               
        @.  .=+:..     :+%@@@           @%:                          :@@            
        @                  .#@        @@:                              .%           
       @#     {TermColors.bold}CNV caller{TermColors.reset}   .#@       @+                                  =@         
       @+                  .%       @-                                    -@        
       @-                  .@      @+                                      =@       
       %.  :##.  :::..     :@      #           .....         ...           .@       
      @+   =.+. .=-=+-     :@     @+          -@@@@@-      :@@@@@:          -@      
      #     .==+.:  -.     -:%@   @-          @#.%@@@     :@=:@@@@:         .@      
     @:     :-::=.  =::.:. +. :%@ @:          @@@@@@@     :@@@@@@@:         .%      
    @=.      ..-=. .++    .@*.  =@@           -@@@@@-      :@@@@@:          .%      
     @%=.                 -@ %:  .#                                         .*=@    
         @@%*+===--------=#@  @*..+              .............              .# .%   
                                @==              -###########*               #. .%  
                                 @=              :%##########+               *:  :@ 
                                 @-               .-#######*.                *:   +@
                                 @-                    ...                   *:    %
                                 @-                         :-------------.  **.   #
                                 @=                         -   {TermColors.bold}{TermColors.Fg.blue}Spectre{TermColors.reset}   :  *@@@##@
                                  *                  +****= :-------------. .#      
                                  @.                 .#**%.                 .%      
                                  @*        -*-=*.   .#**%    .*--*.        +@      
                                   @@:     +-.   +=  -***#=  +:    -=     .#@       
                                     @%=.:%-      :*.#****#.*.      %#. .*@         
                                           +      :@@%****#@@.     .% @@@           
                                           %      =@@@****#@@+     :@               
                                           @+    .@   @**@   %     *@               
                                           =%:   +#****%#****#@.  =%=+=             
                                    -===+++**@= +@@@@@@@@@@@@@@@-*@##***++===-      
                                  --===++**#%%@@@@@@@@@@@@@@@@@@@@@@%%##*+++===-    
                                    ====++**##%%@@@@@@@@@@@@@@@@@@%%##***++===      
                                           =+++******#########*****+++++            
"""


spectre_logo60 = f"""
      @#++#@@                      @*+=--------=+*%             
      @+. .::::--=+#@@         @#-:.              .:-#          
      @+           -::#      @*-..                   .:#        
      %+           =..#     %=.                        .=@      
      *=  {TermColors.bold}CNV caller{TermColors.reset} .#    %=.                          .-@     
      *:             :#   @+:       .::.      .::.       :+     
     *+              =%   #=       -@%@@+.   +@@@@=.     .-@    
     *.             .=.:% *=       +@@@@*:   #@@@@+.      -%    
    @-.             .#+. -#-       .*%@#:    :#@%*:       -#%   
      %+-:::::.....:-* %-.-:         ...........          --=#  
                        @*=:         .=########-          :-.=# 
                          *.         .-*######+:          :-. +%
                          *.           .:-==-:            :-. .%
                          *.                  :----------.:+=..*
                          *:            ..... - {TermColors.bold}{TermColors.Fg.blue}Spectre{TermColors.reset} -.:+ @#@
                          +-            .*##+ ............-*    
                          @*:     +::=:  +**+ .:=:--.    :+@    
                            %+. :+.  .--:***#.--.  .*. .-%      
                               @ +    :+%#***@*.   .#@@@        
                                 @.  .-*@%  %@*-   =*           
                                  #. .=%       *: .*%           
                                    :+@          +*% 
"""


spectre_logo = spectre_logo60


if __name__ == '__main__':
    main()
