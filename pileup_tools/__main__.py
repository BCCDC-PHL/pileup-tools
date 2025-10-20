import argparse
from pileup_tools.pileup_generator import PileupGenerator

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', required=True, help='BAM file of reads aligned to reference')
    parser.add_argument('-b', '--min-base-qual', type=int, default=0, help='Minimum base quality to include base in pileup. Default: 0')
    parser.add_argument('-m', '--min-map-qual', type=int, default=0, help='Minimum mapping quality to include a read in pileup. Default: 0')
    parser.add_argument('-w', '--window-size', type=int, default=10, help='Number of bases to display in the sliding window column. Default: 10')
    parser.add_argument('-o', '--output', required=True, help='Output path of pileup in TSV format')
 
    return parser.parse_args()

def main():
    args = parse_args()
    generator = PileupGenerator(
        window_size=args.window_size, 
        min_base_quality=args.min_base_qual, 
        min_mapping_quality=args.min_map_qual
    )
    generator.generate(args.input, args.output)

if __name__ == '__main__':
    main()
