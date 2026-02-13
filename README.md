# pileup-tools

A toolkit for building and plotting pileup outputs given a SAM/BAM sequence alignment, and detecting mixtures in sequencing data.

## Features

- **Pileup Generation**: Generate detailed pileup statistics from BAM files, including base frequencies, depth, and sliding window analysis.
- **Mixture Detection**: Analyze read count data to detect potential mixtures in sequencing samples, particularly useful for influenza subtyping.

## Installation

### Via pip

```bash
pip install pileup-tools
```

### Via conda

```bash
conda install -c jpalmer pileup-tools
```

### From source

Clone the repository and install:

```bash
git clone https://github.com/BCCDC-PHL/pileup-tools.git
cd pileup-tools
pip install .
```

## Requirements

- Python >= 3.9
- pysam >= 0.23.0
- pandas >= 2.0.0

## Usage

The `pileup-tools` command provides two subcommands: `pileup` and `mixture`.

### Pileup Generation

Generate pileup statistics from a BAM file:

```bash
pileup-tools pileup -i input.bam -o output.tsv
```

Options:
- `-i, --input`: BAM file of reads aligned to reference (required)
- `-b, --min-base-qual`: Minimum base quality to include base in pileup (default: 0)
- `-m, --min-map-qual`: Minimum mapping quality to include a read in pileup (default: 0)
- `-w, --window-size`: Number of bases to display in the sliding window column (default: 10)
- `-p, --num-processes`: Number of parallel processes to use for processing multiple contigs (default: number of CPU cores)
- `-o, --output`: Output path of pileup in TSV format (required)

The output TSV contains columns: contig, position, depth, A, C, G, T, del, N, base, max_freq, window.

### Mixture Detection

Detect mixtures from read count data:

```bash
pileup-tools mixture -i read_counts.tsv -c results.csv
```

Options:
- `-i, --input`: Input read counts TSV file (required)
- `-c, --csv-output`: Output path for CSV results (required)
- `-x, --mixture-output`: Optional output path for mixture file
- `-j, --json-output`: Optional output path for JSON results
- `-t, --threshold`: Threshold for mixture detection (default: 0.05)

## Examples

### Generating Pileup

```bash
pileup-tools pileup -i aligned_reads.bam -o pileup_output.tsv -b 20 -m 30 -w 20
```

This generates a pileup with minimum base quality 20, mapping quality 30, and window size 20.

### Detecting Mixtures

```bash
pileup-tools mixture -i sample_read_counts.tsv -c mixture_results.csv -t 0.1
```

This analyzes the read counts with a mixture threshold of 0.1 and outputs results to CSV.

## Development

To set up a development environment:

```bash
conda env create -f environment.yml
conda activate pileup-tools
```

Or using pip:

```bash
pip install -e .
```

## Contributing

Contributions are welcome! Please open an issue or submit a pull request on GitHub.

## License

This project is licensed under the MIT License.

## Authors

- John Palmer
- BCCDC-PHL

## Version

0.1.1
