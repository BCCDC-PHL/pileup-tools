import argparse
from pileup_tools.pileup_generator import PileupGenerator
from pileup_tools.mixture_detector import MixtureDetector

def parse_args():
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest='tool', help='Choose the tool to run', required=True)
    
    # Subparser for PileupGenerator
    pileup_parser = subparsers.add_parser('pileup', help='Generate pileup from BAM file')
    pileup_parser.add_argument('-i', '--input', required=True, help='BAM file of reads aligned to reference')
    pileup_parser.add_argument('-b', '--min-base-qual', type=int, default=0, help='Minimum base quality to include base in pileup. Default: 0')
    pileup_parser.add_argument('-m', '--min-map-qual', type=int, default=0, help='Minimum mapping quality to include a read in pileup. Default: 0')
    pileup_parser.add_argument('-w', '--window-size', type=int, default=10, help='Number of bases to display in the sliding window column. Default: 10')
    pileup_parser.add_argument('-p', '--num-processes', type=int, default=None, help='Number of parallel processes to use. Default: number of CPU cores')
    pileup_parser.add_argument('-o', '--output', required=True, help='Output path of pileup in TSV format')
    
    # Subparser for MixtureDetector
    mixture_parser = subparsers.add_parser('mixture', help='Detect mixtures from read count data')
    mixture_parser.add_argument('-i', '--input', required=True, help='Input read counts TSV file')
    mixture_parser.add_argument('-c', '--csv-output', required=True, help='Output path for CSV results')
    mixture_parser.add_argument('-x', '--mixture-output', help='Optional output path for mixture file')
    mixture_parser.add_argument('-j', '--json-output', help='Optional output path for JSON results')
    mixture_parser.add_argument('-t', '--threshold', type=float, default=0.05, help='Threshold for mixture detection. Default: 0.05')
    
    return parser.parse_args()

def main():
    args = parse_args()
    if args.tool == 'pileup':
        generator = PileupGenerator(
            window_size=args.window_size, 
            min_base_quality=args.min_base_qual, 
            min_mapping_quality=args.min_map_qual,
            num_processes=args.num_processes
        )
        generator.generate(args.input, args.output)
    elif args.tool == 'mixture':
        detector = MixtureDetector(args.threshold)
        detector.compute_mixtures(args.input, args.csv_output, args.mixture_output, args.json_output)

if __name__ == '__main__':
    main()
