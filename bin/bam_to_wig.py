#!/usr/bin/env python
"""Convert BAM files to Transit-compatible WIG format.

This script extracts transposon insertion counts from BAM files and outputs
them in WIG format, with special handling for TA-site specific counting
(used in Transit essentiality analysis).

Usage:
    bam_to_wig.py <BAM file> [<YAML config>]
    [--outfile=<output file name>
     --chrom=<chrom>
     --start=<start>
     --end=<end>
     --fasta=<fasta>
     --transposon=<transposon_type>
     --ta-position=<ta-position>]

Arguments:
    BAM file: Input BAM file with alignments
    --fasta: Reference FASTA file (required for non-TN5 analysis)
    --chrom: Limit to specific chromosome (default: all)
    --start, --end: Genomic region bounds (1-indexed, inclusive)
    --transposon: Transposon type - 'tn5' or other (default: m)
    --ta-position: TA site position mode - 'internal_3prime' or 'adjacent_5prime'
    --normalize: Normalize counts to CPM (counts per million)
    --outfile: Output WIG file path
"""

import logging
import os
import sys
from contextlib import contextmanager
from optparse import OptionParser

import pysam

__version__ = "1.0.0"

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(levelname)s: %(message)s',
    stream=sys.stdout
)
logger = logging.getLogger(__name__)


def get_dict_value(dictionary, key, default=0):
    """Safely retrieve dictionary value with default fallback."""
    return dictionary.get(key, default)


@contextmanager
def indexed_bam(bam_file):
    """Context manager for BAM file access with auto-indexing.
    
    Args:
        bam_file: Path to BAM file
        
    Yields:
        pysam.AlignmentFile object
    """
    bai_path = bam_file + ".bai"
    if not os.path.exists(bai_path):
        logger.info(f"Creating BAM index: {bai_path}")
        pysam.index(bam_file)
    
    sam_reader = pysam.AlignmentFile(bam_file, "rb")
    try:
        yield sam_reader
    finally:
        sam_reader.close()


def get_read_insertion_position(read, ta_position):
    """Extract insertion site position from aligned read.
    
    Args:
        read: pysam AlignedSegment
        ta_position: 'internal_3prime' or 'adjacent_5prime'
        
    Returns:
        Genomic position of insertion (0-indexed)
    """
    if ta_position == 'internal_3prime':
        # For 3' end of insertion: end of read indicates 3' flank
        # Subtract 2: -1 for 0-indexed coords, -1 to get actual insertion position
        if read.is_reverse:
            return read.reference_start
        else:
            return read.reference_end - 2
    
    elif ta_position == 'adjacent_5prime':
        # For 5' end of insertion: start of read indicates 5' flank
        if read.is_reverse:
            return read.reference_end
        else:
            return read.reference_start - 2
    
    else:
        raise ValueError(f"Unknown ta_position mode: {ta_position}")


def count_reads_at_positions(bam_file, chrom, start, end, ta_position):
    """Count reads at each position in region.
    
    Args:
        bam_file: Path to BAM file
        chrom: Chromosome name
        start, end: Region boundaries (0-indexed)
        ta_position: How to interpret insertion position
        
    Returns:
        Dictionary mapping position to count {'+': {...}, '-': {...}}
    """
    counts = {'+': {}, '-': {}}
    
    with indexed_bam(bam_file) as work_bam:
        for read in work_bam.fetch(chrom, start, end):
            if read.is_unmapped:
                continue
            
            pos = get_read_insertion_position(read, ta_position)
            strand = '-' if read.is_reverse else '+'
            
            counts[strand][pos] = counts[strand].get(pos, 0) + 1
    
    return counts


def find_ta_sites(fasta_file, chrom, start, end):
    """Locate all TA sites in region.
    
    Args:
        fasta_file: Path to reference FASTA
        chrom: Chromosome name
        start, end: Region boundaries
        
    Returns:
        List of 0-indexed positions where 'TA' occurs
    """
    with pysam.FastaFile(fasta_file) as fasta:
        chrom_seq = fasta.fetch(chrom, start, end)
        ta_sites = []
        
        for i in range(len(chrom_seq) - 1):
            if chrom_seq[i:i+2].upper() == 'TA':
                ta_sites.append(start + i)
        
        return ta_sites


def write_wig_header(out_handle, bam_file):
    """Write WIG track header."""
    track_name = os.path.splitext(os.path.basename(bam_file))[0]
    out_handle.write(
        f"track type=wiggle_0 name={track_name} visibility=full\n"
    )


def write_bam_track(bam_file, regions, out_handle, normalize=False, 
                    fasta_file=None, transposon_type='m', ta_position=None):
    """Process BAM file and write WIG format output.
    
    Args:
        bam_file: Input BAM file path
        regions: List of (chrom, start, end) tuples to process
        out_handle: Output file handle
        normalize: If True, normalize to CPM
        fasta_file: Reference FASTA for TA site identification
        transposon_type: Type of transposon ('tn5' or other)
        ta_position: Insertion position mode for non-TN5
        
    Returns:
        Tuple of (chromosome_sizes, is_valid)
    """
    if transposon_type.lower() != 'tn5' and not ta_position:
        raise ValueError(
            "ta_position required for non-TN5 transposon analysis"
        )
    
    if transposon_type.lower() != 'tn5' and not fasta_file:
        raise ValueError(
            "fasta_file required for non-TN5 transposon analysis"
        )
    
    write_wig_header(out_handle, bam_file)
    
    normal_scale = 1e6
    is_valid = False
    
    with indexed_bam(bam_file) as work_bam:
        # Get chromosome info
        chr_sizes = list(zip(work_bam.references, work_bam.lengths))
        
        # Expand 'all' to all chromosomes
        if len(regions) == 1 and regions[0][0] == 'all':
            regions = [(name, 0, length) for name, length in chr_sizes]
        
        # Calculate total reads if normalizing
        total_reads = None
        if normalize:
            total_reads = sum(1 for r in work_bam.fetch() if not r.is_unmapped)
            logger.info(f"Total mapped reads: {total_reads}")
        
        # Process each region
        for chrom, start, end in regions:
            # Validate chromosome in BAM
            if chrom not in work_bam.references:
                logger.warning(f"Chromosome '{chrom}' not in BAM header, skipping")
                continue
            
            # For non-TN5, validate chromosome in FASTA before processing
            if transposon_type.lower() != 'tn5':
                fasta = pysam.FastaFile(fasta_file)
                if chrom not in fasta.references:
                    logger.warning(f"Chromosome '{chrom}' not in FASTA, skipping")
                    fasta.close()
                    continue
                fasta.close()
            
            # Set end to chromosome length if not specified
            if end is None:
                chr_index = work_bam.references.index(chrom)
                end = work_bam.lengths[chr_index]
            
            logger.info(f"Processing {chrom}:{start}-{end}")
            
            # Count reads at each position
            counts = count_reads_at_positions(
                bam_file, chrom, start, end, ta_position
            )
            
            # For non-TN5, require counting at TA sites only
            if transposon_type.lower() != 'tn5':
                # Find all TA sites in region
                ta_sites = find_ta_sites(fasta_file, chrom, start, end)
                
                # Aggregate counts across both strands at each TA site
                ta_counts = {}
                for ta_pos in ta_sites:
                    ta_counts[ta_pos] = (
                        get_dict_value(counts['+'], ta_pos, 0) +
                        get_dict_value(counts['-'], ta_pos, 0)
                    )
                
                # Calculate statistics for QC
                total_at_ta = sum(ta_counts.values())
                total_off_ta = sum(
                    count for strand in counts.values()
                    for pos, count in strand.items()
                    if pos not in ta_counts
                )
                
                if total_at_ta > 0:
                    ratio_at_ta = total_at_ta / (total_at_ta + total_off_ta)
                else:
                    ratio_at_ta = 0.0
                
                sites_with_counts = sum(1 for c in ta_counts.values() if c > 0)
                occupancy = sites_with_counts / len(ta_sites) if ta_sites else 0.0
                
                logger.info(
                    f"  TA sites: {len(ta_sites)} total, "
                    f"{sites_with_counts} occupied ({occupancy:.1%})"
                )
                logger.info(
                    f"  Counts: {total_at_ta} at TA sites, "
                    f"{total_off_ta} off-target ({ratio_at_ta:.1%} on-target)"
                )
                
                # Write to WIG file
                out_handle.write(f"variableStep chrom={chrom}\n")
                
                for pos in sorted(ta_counts.keys()):
                    count = ta_counts[pos]
                    if normalize and total_reads:
                        norm_count = float(count) / total_reads * normal_scale
                    else:
                        norm_count = count
                    
                    out_handle.write(f"{pos + 1} {norm_count:.1f}\n")
                
                is_valid = True
            
            else:
                logger.error("TN5 mode not yet supported")
        
        return chr_sizes, is_valid


def main(bam_file, chrom='all', start=0, end=None, outfile=None, 
         normalize=False, fasta_file=None, transposon_type='m', 
         ta_position=None):
    """Main entry point for BAM to WIG conversion.
    
    Args:
        bam_file: Input BAM file
        chrom: Chromosome to process (default: 'all')
        start: Region start (1-indexed, default: 0)
        end: Region end (1-indexed, optional)
        outfile: Output WIG file path (optional, auto-generated if not provided)
        normalize: Normalize to CPM (default: False)
        fasta_file: Reference FASTA file
        transposon_type: Transposon type (default: 'm')
        ta_position: TA position mode (required for non-TN5)
    """
    # Validate input
    if not os.path.exists(bam_file):
        logger.error(f"BAM file not found: {bam_file}")
        sys.exit(1)
    
    if transposon_type.lower() != 'tn5':
        if not fasta_file or not os.path.exists(fasta_file):
            logger.error("FASTA file required and not found")
            sys.exit(1)
        if not ta_position:
            logger.error("ta_position required for non-TN5 analysis")
            sys.exit(1)
    
    # Set output file
    if outfile is None:
        outfile = f"{os.path.splitext(bam_file)[0]}.wig"
    
    # Check input != output
    if os.path.abspath(bam_file) == os.path.abspath(outfile):
        logger.error("Input and output files are the same")
        sys.exit(1)
    
    # Convert coordinates (1-indexed input to 0-indexed)
    if start > 0:
        start = int(start) - 1
    if end is not None:
        end = int(end)
    
    logger.info(f"Input: {bam_file}")
    logger.info(f"Output: {outfile}")
    
    regions = [(chrom, start, end)]
    
    try:
        with open(outfile, 'w') as out_handle:
            chr_sizes, is_valid = write_bam_track(
                bam_file, regions, out_handle,
                normalize=normalize,
                fasta_file=fasta_file,
                transposon_type=transposon_type,
                ta_position=ta_position
            )
        
        if is_valid:
            logger.info(f"Successfully wrote {outfile}")
        else:
            logger.warning(f"Output written but validity check failed")
    
    except Exception as e:
        logger.error(f"Error during processing: {e}", exc_info=True)
        sys.exit(1)


if __name__ == "__main__":
    parser = OptionParser(version=f"%prog {__version__}")
    parser.add_option(
        "-o", "--outfile", dest="outfile",
        help="Output WIG file path"
    )
    parser.add_option(
        "-c", "--chrom", dest="chrom", default='all',
        help="Chromosome to process (default: all)"
    )
    parser.add_option(
        "-s", "--start", dest="start", default=0,
        help="Region start position (1-indexed)"
    )
    parser.add_option(
        "-e", "--end", dest="end",
        help="Region end position (1-indexed)"
    )
    parser.add_option(
        "-n", "--normalize", dest="normalize",
        action="store_true", default=False,
        help="Normalize to CPM"
    )
    parser.add_option(
        "-f", "--fasta", dest="fasta_file",
        help="Reference FASTA file (required for non-TN5)"
    )
    parser.add_option(
        "-y", "--transposon", dest="transposon_type", default='m',
        help="Transposon type: 'tn5' or other (default: m)"
    )
    parser.add_option(
        "-p", "--ta-position", dest="ta_position",
        help="TA position mode: 'internal_3prime' or 'adjacent_5prime'"
    )
    
    options, args = parser.parse_args()
    
    if len(args) != 1:
        logger.error("Incorrect number of arguments")
        print(__doc__)
        sys.exit(1)
    
    main(
        bam_file=args[0],
        chrom=options.chrom,
        start=options.start,
        end=options.end,
        outfile=options.outfile,
        normalize=options.normalize,
        fasta_file=options.fasta_file,
        transposon_type=options.transposon_type,
        ta_position=options.ta_position
    )