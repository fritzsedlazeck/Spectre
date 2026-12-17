
<p align="center">
  <img src="logo.png" alt="Alt text" width="300" />
</p>


[![Python](https://img.shields.io/badge/Python-+3.13-blue?style=for-the-badge)](https://python.org)
[![Spectre](https://img.shields.io/badge/Spectre-1.0.0-orange?style=for-the-badge)](https://python.org)

# Spectre - Long read CNV caller
Spectre is a long read copy number variation (CNV) caller. 
Spectre is designed to detect large CNVs (>100kb) in a couple of minutes depending on your hardware.

To calculate CNVs Spectre uses primarily the coverage (Read depth) data. 
However, it can also use SNV data to detect loss of heterozygosity (LoH) regions.
Additionally, Spectre can use the breakpoint (SNF) data from Sniffles to improve the CNV calling. However, it has to be converted to the SNFJ format using [snf2json](https://github.com/philippesanio/snf2json).


The CNV output of Spectre is stored in three files, VCF, BED and .SPC which can be used in the population mode.

Furthermore, Spectre offers a population mode, which can be used to search for CNV support in multiple samples. 
Compared to other tools, Spectre searches not only in the final CNVs but also in CNV candidates which did not qualify for the final output of Spectre.
## Install Spectre

Install Spectre with Pip:
```bash
pip install spectre-cnv
```
Get the latest changes by building Spectre from source on your own and install it locally in your conda environment.
```bash
pip install build
git clone https://github.com/fritzsedlazeck/Spectre.git
cd ./Spectre
python3 -m build
pip install dist/spectre_cnv-<VERSION>.tar.gz # replace <VERSION> with e.g. 1.0.0

# Test if the correct version of spectre was installed
spectre version
```

Setup a conda environment for Spectre (copy and paste the following commands)
```bash
conda create -n spectre python=3.13.18 pysam==0.24.1 numpy==2.5.5 pandas==3.1.2 matplotlib==3.11.2 scipy==1.18.1 tqdm==4.70.1 polars==2.2.0 pyarrow==23.0.1
conda activate spectre
```
Next run in spectere directory:
```bash
pip install .   
```
Alternatively, you can use pip for installing the packages stored in the requirements txt

```bash
conda create -n spectre python=3.13.18 pip -y
conda activate spectre
pip install -r requirements.txt
```
or install everything manually (check for package version in the requirements.txt file)

|Program| Conda                                       |
|-------|---------------------------------------------|
| python3 | conda install python=3.13.18                   |
| pysam | conda install -c bioconda pysam=0.24.1      |
| pandas| conda install -c anaconda pandas==3.1.2     |
| numpy| conda install -c anaconda numpy==2.5.5     |
| scipy| conda install -c anaconda scipy==1.18.1     |
| matplotlib| conda install -c anaconda matplotlib==3.11.2 |
| tqdm| conda install -c anaconda tqdm==4.70.1     |
| polars| conda install -c conda-forge polars==2.2.0 |
| pyarrow| conda install -c conda-forge pyarrow==23.0.1 |



## How to run
Spectre need as input:

Prerequisites:
Extract the coverage data from a BAM using [Mosdepth](https://github.com/brentp/mosdepth).
Example command:
```bash
mosdepth -t 8 -x -b 1000 -Q 20 "${out_path}/${sample_id}" "${bam_path}"
```

>IMPORTANT: We recommend to run **Mosdepth** with a **bin size of 1kb** and a **mapping quality of at least 20** (-Q 20), as Spectre is optimized for that. 

- The region coverage file (Mosdepth)
- SampleID e.g.
- Output directory 
- Reference genome (can be bgzip compressed)
- Blacklist
- SNV VCF (can be omitted with flag `--no-snv-file`)

Optional
- **MDR** file `--metatada`(highly recommended for speed!)  it speeds up the analysis time (if not already generated, Spectre will do that for you. You can also use the MDR file for every sample which has been aligned to the same reference genome)
- SNF data from Sniffles (if parsed through [snf2json](https://github.com/philippesanio/snf2json))
- Minimum CNV length `--min-cnv-len` followed by an integer in base pairs (e.g., `25000` for 25 kbp)


## Run Spectre
### MDR file
MDR files hold the information of N regions in the reference genome and restrict Spectre of using data from those regions. 
We are providing sample MDR files for the reference genomes GRCh37 and GRCh38.

If not provided, Spectre will generate a MDR file for you, which can take some time. 
Thus, we highly recommend to generate a MDR file for your reference genome before running Spectre on multiple samples which have been aligned to the same reference.


Providing an MDR file will save you an substantial amount of time, as Spectre will not have to calculate the N regions for every sample.

Generagtion of MDR file can be with either the `RemoveNs` or `CNVCaller` command. In the latter case, the MDR (metadata.mdr) file will be saved in the output directory of the sample.
```bash
spectre RemoveNs \
  --reference reference.fasta.gz \
  --output-dir output_directory_path/
```
Later when running spectre use the created DMR file `name_of_metadata_file.mdr` with the `--metadata` i.e., `--metadata /path/to/name_of_metadata_file.mdr`   

### Blacklists
The blacklist is a supplementary file to the MDR file. It contains regions which should be ignored by Spectre.
Those regions are based on gap data from USCS. 
During testing we found that the gap data is not totally sufficient masking high frequency coverage regions such as telomeric and centromeric regions.
Thus we have extended the especially those problematic regions in the blacklist file. (grch37_blacklist_spectre.bed and grch38_blacklist_spectre.bed)

### Run Spectre with a single sample
```bash
spectre CNVCaller \
  --coverage mosdepth/sampleid/mosdepth.regions.bed.gz \
  --sample-id sampleid \
  --output-dir sampleid_output_directory_path/ \
  --reference reference.fasta.gz \
  --metadata metadata.mdr \
  --blacklist blacklist.bed \
  --snv sampleid_snvs.vcf.gz
```
If you do not have SNVs for your sample, you can omit the `--snv` flag but must provide a `--no-snv-file` flag to continue the analysis without SNVs.

### Population mode
Run Spectre in population mode with two or more samples:
>INFO: Spectre produces an intermediate file (.spc) which contains all calculated CNVs from a given samples. They are 
> located in the output folder of given sample.

```bash
spectre population \
  --candidates /path/to/sample1.spc /path/to/sample2.spc \
  --sample-id output_name \
  --output-dir sampleid_output_directory_path/
```
Optional the reciprocal overlapp can be adjusted with `--reciprocal-overlap` followed by a float value (e.g., `0.8`).
### Docker
To run Spectre in a Docker container, use the following command:
```bash
# Build the docker image
docker compose -f docker-compose-spectre.yaml build
# Test the docker image
docker run philippesanio/spectre-cnv:latest version
# Run Spectre CNVCaller example
docker run -it \
-v /path/to/input:/input \
-v /path/to/output:/output \
-v /path/to/reference:/ref \
-v /path/to/snv:/snv \
-v /path/to/snfj:/snfj \
philippesanio/spectre-cnv:latest \
CNVCaller \
--coverage /input/coverage.regions.bed.gz \
--sample-id <sample_name> \
--output-dir /output/ \
--reference /ref/grch38.fa.gz \
--metadata /data/grch38.mdr \
--blacklist /data/grch38_blacklist_spectre.bed \
--min-cnv-len 25000 \
--ploidy-chr X:2 \
--snv /snv/merge_output.vcf.gz \
--snfj /snfj/NA11428_grch37.snfj.gz
```

### Help
```
usage: spectre <command> [<args>]
    Spectre:
        CNVCaller:
            [Required]
                --coverage     Path to the coverage file from Mosdepth output. Expects the following files:
                                   <prefix>.regions.bed.gz must be indexed (e.g., <prefix>.regions.bed.gz.csi/tbi)
                               Can be one or more paths. However, providing multiple samples is only intended to
                               work with the --population flag. Example:
                                    --coverage /path/md1.regions.gz /path/md2.regions.gz
                --sample-id    Sample name/ID. Can be one or more ID. However, providing multiple sample ids is only
                               intended to work with the --population flag. Example:
                                    --sample-id id1 id2
                --output-dir   Output directory
                --reference    Reference sequence used for mapping (for N removal)

            [Conditional]
                --snv          Path to the VCF file containing the SNV for the same sample CNV want to be called (Required)
                --no-snv-file  If provided --snv requirement will be disabled

            [Optional, if missing it will be created]
                --metadata     Metadata file for Ns removal (this will speed up Spectre massively if provided)
                --n-size       Required amount_percent of consecutive Ns to be considered an NRegion
                               in the reference sequence (Default = 5)

            [Optional]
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

        RemoveNs:
            [Required]
                --reference    Reference genome used for mapping
                --output-dir   Output dir
                --output-file  Output file for results
            [Optional]
                --n-size       Required amount_percent of consecutive Ns to be considered an NRegion
                               in the reference sequence (Default = 5)
                --save-only    Will only save the metadata file and not show the results on screen (Default = False)

        Population:
            [Required]
                --candidates   At least two .spc.gz sample files which should be used in the population mode.
                               (e.g. sample1.spc.gz sample2.spc.gz)
                --sample-id    The name of the sample-id will be added accordingly at the output.
                               (e.g. population_mode_<sample-id>.vcf.gz)
                --output-dir   Path of the output directory
            [Optional]
                --reference    Reference sequence
                --reciprocal-overlap        Minimum reciprocal overlap for supporting variants [0.0 - 1.0]
                                            (Default = 0.8)
                --disable-quality-filter    Disables the quality filter for the population mode. Spectre will also
                                            search for supporting CNVs in the .SPC files, which have not been reported
                                            as final CNVs in the VCF and BED file.
                --snfj-only    Reports only CNVs which are supported by SNFJ data.
        Version:
            version    Shows current version/build
```