#!/usr/bin/env python3
import pysam
import argparse
from collections import Counter

class PileupGenerator:
    """
    A class to generate pileup statistics from a BAM file and write them to a TSV file.
    """
    
    def __init__(self, window_size=10, min_base_quality=0, min_mapping_quality=0):
        """
        Initialize the PileupGenerator with parameters.
        
        Args:
            window_size (int): Size of sliding window
            min_base_quality (int): Minimum base quality to consider (default: 0)
            min_mapping_quality (int): Minimum mapping quality to consider (default: 0)
        """
        self.window_size = window_size
        self.min_base_quality = min_base_quality
        self.min_mapping_quality = min_mapping_quality
    
    def process_region(bamfile_path, reference, start, end, min_base_quality, min_mapping_quality):
        """Process a specific genomic region"""
        results = []
        
        with pysam.AlignmentFile(bamfile_path, "rb") as bamfile:
            for plup_column in bamfile.pileup(
                reference,
                start=start,
                end=end,
                ignore_orphans=False,
                min_base_quality=min_base_quality,
                min_mapping_quality=min_mapping_quality
            ):
                bases = plup_column.get_query_sequences(mark_matches=False, 
                                                        mark_ends=False,
                                                        add_indels=True)
                counts = Counter(bases)
                freqs = {base: counts.get(base, 0) for base in ['A', 'T', 'G', 'C', '-', 'N']}
                
                depth = sum(freqs.values())
                top_base = max(freqs, key=lambda x : freqs.get(x))
                max_freq = round(freqs.get(top_base, 0) / depth, 2) if depth != 0 else 0
                
                results.append((
                    plup_column.reference_pos, 
                    plup_column.pos + 1,  # 1-based coordinates
                    depth,
                    *freqs.values(),
                    top_base,
                    max_freq
                ))
        
        return results

    def compute_chunks(bam_path, n_threads):
        """Compute chunks for parallel processing"""

        bam_file = pysam.AlignmentFile(bam_path, "rb")
        length = bam_file.lengths[0]
        chunk_size = length // n_threads

        if length % n_threads != 0:
            chunk_size += 1 
            
        chunks = []
        for start in range(0, length, chunk_size):
            end = min(start + chunk_size, length)
            chunks.append((start, end))
        return chunks

    def generate(self, bamfile_path, output_path):
        """
        Generate pileup statistics and write to the output file.
        
        Args:
            bamfile_path (str): Path to the BAM file
            output_path (str): Path to output TSV file
        
        Returns:
            list: List of dictionaries containing pileup data for each position.
        """
        # Prepare a list to collect data for DataFrame and plotting
        pileup_data = []
        
        with pysam.AlignmentFile(bamfile_path, "rb") as bamfile, open(output_path, 'w') as outfile:
            outfile.write("\t".join(["contig", "position", "depth", "A", "C", "G", "T",  "del", "N", 'base', 'max_freq', 'window']) + '\n')
            
            # Iterate through each reference sequence in the BAM file
            for reference in bamfile.references:
                sliding_window = []
                # Generate pileup for current reference sequence
                for plup_column in bamfile.pileup(
                    reference,
                    ignore_orphans=False,
                    min_base_quality=self.min_base_quality,
                    min_mapping_quality=self.min_mapping_quality
                ):
                    freqs = {'A': 0, 'T': 0, 'G': 0, 'C': 0, '-': 0, 'N': 0}
                    
                    # Count bases at current position
                    for plup_read in plup_column.pileups:
                        if plup_read.is_del:
                            freqs['-'] += 1
                        else:
                            base = plup_read.alignment.query_sequence[plup_read.query_position]
                            freqs[base] += 1
                    
                    # Calculate depth (excluding refskips)
                    base_freqs = [freqs[base] for base in "ACGT-"]
                    depth = sum(base_freqs)
                    top_base = max(freqs, key=lambda x : freqs.get(x))
                    max_freq = max(base_freqs) / depth if depth != 0 else 0
                    max_freq = round(max_freq, 2)
                
                    if len(sliding_window) > int(self.window_size):
                        sliding_window.pop(0)
                    
                    # Prepare output for TSV
                    outputs = [
                        plup_column.reference_name,
                        plup_column.pos + 1,  # 1-based coordinates
                        depth,
                        freqs['A'],
                        freqs['C'],
                        freqs['G'],
                        freqs['T'],
                        freqs['-'],
                        freqs['N'], 
                        top_base,
                        max_freq,
                        "".join(sliding_window)
                    ]
                    outputs = [str(x) for x in outputs]
                    
                    outfile.write("\t".join(outputs) + '\n')
                    sliding_window.append(top_base)
                    
                    # Collect data for DataFrame
                    pileup_data.append({
                        'contig': plup_column.reference_name,
                        'position': plup_column.pos + 1,
                        'max_freq': max_freq,
                        'window': "".join(sliding_window),
                        'top_base': top_base,
                        'depth': depth
                    })
        
        return pileup_data

