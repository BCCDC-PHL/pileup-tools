#!/usr/bin/env python3
import pysam
from multiprocessing import Pool, cpu_count


def _process_reference(args):
    """
    Process a single reference sequence and generate pileup statistics.
    
    This is a module-level function to enable pickling for multiprocessing.
    
    Args:
        args: Tuple containing (bamfile_path, reference, window_size, 
              min_base_quality, min_mapping_quality)
    
    Returns:
        tuple: (output_lines, pileup_data) for this reference
    """
    bamfile_path, reference, window_size, min_base_quality, min_mapping_quality = args
    
    output_lines = []
    pileup_data = []
    sliding_window = []
    
    with pysam.AlignmentFile(bamfile_path, "rb") as bamfile:
        for plup_column in bamfile.pileup(
            reference,
            ignore_orphans=False,
            min_base_quality=min_base_quality,
            min_mapping_quality=min_mapping_quality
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
            top_base = max(freqs, key=lambda x: freqs.get(x))
            max_freq = max(base_freqs) / depth if depth != 0 else 0
            max_freq = round(max_freq, 2)
            
            if len(sliding_window) > int(window_size):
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
            
            output_lines.append("\t".join(outputs))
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
    
    return output_lines, pileup_data


class PileupGenerator:
    """
    A class to generate pileup statistics from a BAM file and write them to a TSV file.
    """
    
    def __init__(self, window_size=10, min_base_quality=0, min_mapping_quality=0, num_processes=None):
        """
        Initialize the PileupGenerator with parameters.
        
        Args:
            window_size (int): Size of sliding window
            min_base_quality (int): Minimum base quality to consider (default: 0)
            min_mapping_quality (int): Minimum mapping quality to consider (default: 0)
            num_processes (int): Number of parallel processes to use. 
                                 Default: None (uses number of CPU cores)
        """
        self.window_size = window_size
        self.min_base_quality = min_base_quality
        self.min_mapping_quality = min_mapping_quality
        self.num_processes = num_processes if num_processes is not None else cpu_count()
    
    def generate(self, bamfile_path, output_path):
        """
        Generate pileup statistics and write to the output file.
        
        Uses multiprocessing to parallelize across reference sequences (contigs).
        
        Args:
            bamfile_path (str): Path to the BAM file
            output_path (str): Path to output TSV file
        
        Returns:
            list: List of dictionaries containing pileup data for each position.
        """
        # Get list of references from BAM file
        # Note: Each worker process opens its own file handle, which is required
        # since file handles cannot be shared across processes
        with pysam.AlignmentFile(bamfile_path, "rb") as bamfile:
            references = list(bamfile.references)
        
        # If only one reference or num_processes is 1, use sequential processing
        if len(references) <= 1 or self.num_processes == 1:
            return self._generate_sequential(bamfile_path, output_path)
        
        # Prepare arguments for parallel processing
        process_args = [
            (bamfile_path, ref, self.window_size, self.min_base_quality, self.min_mapping_quality)
            for ref in references
        ]
        
        # Process references in parallel
        # Note: Pool.map preserves the order of results matching the input order
        num_workers = min(self.num_processes, len(references))
        with Pool(processes=num_workers) as pool:
            results = pool.map(_process_reference, process_args)
        
        # Combine results and write output
        all_pileup_data = []
        with open(output_path, 'w') as outfile:
            outfile.write("\t".join(["contig", "position", "depth", "A", "C", "G", "T", "del", "N", 'base', 'max_freq', 'window']) + '\n')
            
            for output_lines, pileup_data in results:
                for line in output_lines:
                    outfile.write(line + '\n')
                all_pileup_data.extend(pileup_data)
        
        return all_pileup_data
    
    def _generate_sequential(self, bamfile_path, output_path):
        """
        Generate pileup statistics sequentially (original implementation).
        
        Used when there's only one reference or when num_processes is 1.
        
        Args:
            bamfile_path (str): Path to the BAM file
            output_path (str): Path to output TSV file
        
        Returns:
            list: List of dictionaries containing pileup data for each position.
        """
        pileup_data = []
        
        with pysam.AlignmentFile(bamfile_path, "rb") as bamfile, open(output_path, 'w') as outfile:
            outfile.write("\t".join(["contig", "position", "depth", "A", "C", "G", "T", "del", "N", 'base', 'max_freq', 'window']) + '\n')
            
            for reference in bamfile.references:
                sliding_window = []
                for plup_column in bamfile.pileup(
                    reference,
                    ignore_orphans=False,
                    min_base_quality=self.min_base_quality,
                    min_mapping_quality=self.min_mapping_quality
                ):
                    freqs = {'A': 0, 'T': 0, 'G': 0, 'C': 0, '-': 0, 'N': 0}
                    
                    for plup_read in plup_column.pileups:
                        if plup_read.is_del:
                            freqs['-'] += 1
                        else:
                            base = plup_read.alignment.query_sequence[plup_read.query_position]
                            freqs[base] += 1
                    
                    base_freqs = [freqs[base] for base in "ACGT-"]
                    depth = sum(base_freqs)
                    top_base = max(freqs, key=lambda x: freqs.get(x))
                    max_freq = max(base_freqs) / depth if depth != 0 else 0
                    max_freq = round(max_freq, 2)
                    
                    if len(sliding_window) > int(self.window_size):
                        sliding_window.pop(0)
                    
                    outputs = [
                        plup_column.reference_name,
                        plup_column.pos + 1,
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
                    
                    pileup_data.append({
                        'contig': plup_column.reference_name,
                        'position': plup_column.pos + 1,
                        'max_freq': max_freq,
                        'window': "".join(sliding_window),
                        'top_base': top_base,
                        'depth': depth
                    })
        
        return pileup_data

