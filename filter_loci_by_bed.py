#!/usr/bin/env python3
"""
Genomic Locus Filtering Tool

This script filters genomic loci from a TSV or TSV.GZ file based on BED regions.
It supports both inclusion (keep loci in BED regions) and exclusion (keep loci 
outside BED regions) modes.
Only the chromosome and 1-based position columns are written. Duplicate
coordinates are collapsed, and output is sorted lexicographically by chromosome
and numerically by position. Chromosome names are matched without normalization.

Author: Computational Biology Expert
Date: January 26, 2026
"""

import argparse
import csv
import gzip
import io
from itertools import groupby
import logging
import os
import stat
import sys
import tempfile
from pathlib import Path
from typing import Tuple

import polars as pl
from pybedtools import BedTool

# Polars 0.19 (the MARINE environment) exposes the string dtype as Utf8;
# newer releases expose String. Keep this adapter usable in both environments
# without upgrading the pinned MARINE stack.
STRING_DTYPE = getattr(pl, "String", None) or getattr(pl, "Utf8")
import inspect
READ_CSV_SCHEMA_KW = ("schema_overrides" if "schema_overrides" in inspect.signature(pl.read_csv).parameters
                      else "dtypes" if "dtypes" in inspect.signature(pl.read_csv).parameters
                      else None)
if READ_CSV_SCHEMA_KW is None:
    raise RuntimeError("Installed Polars exposes neither schema_overrides nor dtypes")
WRITE_CSV_HEADER_KW = ("include_header" if "include_header" in inspect.signature(pl.DataFrame.write_csv).parameters
                       else "has_header")


def setup_logging(verbose: bool = False) -> None:
    """
    Configure logging settings.
    
    Args:
        verbose: If True, set logging level to DEBUG; otherwise INFO
    """
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )


def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments.
    
    Returns:
        Parsed arguments namespace
    """
    parser = argparse.ArgumentParser(
        description='Filter genomic loci based on BED file regions',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Include only loci present in BED file
  python filter_loci_by_bed.py -i input.tsv.gz -b regions.bed --include -o filtered.tsv.gz
  
  # Exclude loci present in BED file
  python filter_loci_by_bed.py -i input.tsv.gz -b regions.bed --exclude -o filtered.tsv.gz
        """
    )
    
    parser.add_argument(
        '-i', '--input',
        type=str,
        required=True,
        help='Input TSV or TSV.GZ file containing CHR and POS columns'
    )
    
    parser.add_argument(
        '-b', '--bed',
        type=str,
        required=True,
        help='BED or BED.GZ file for filtering regions'
    )
    
    parser.add_argument(
        '-o', '--output',
        type=str,
        required=True,
        help='Output TSV or TSV.GZ path (unique chromosome/position columns only)'
    )
    
    # Filtering mode: mutually exclusive group
    mode_group = parser.add_mutually_exclusive_group(required=True)
    mode_group.add_argument(
        '--include',
        action='store_true',
        help='Include only loci present in BED file regions'
    )
    mode_group.add_argument(
        '--exclude',
        action='store_true',
        help='Exclude loci present in BED file regions'
    )
    
    parser.add_argument(
        '--chr-col',
        type=str,
        default='CHR',
        help='Name of chromosome column (default: CHR)'
    )
    
    parser.add_argument(
        '--pos-col',
        type=str,
        default='POS',
        help='Name of position column (default: POS)'
    )
    
    parser.add_argument(
        '-v', '--verbose',
        action='store_true',
        help='Enable verbose logging'
    )
    
    return parser.parse_args()


def validate_inputs(input_file: str, bed_file: str) -> Tuple[Path, Path]:
    """
    Validate input file paths.
    
    Args:
        input_file: Path to input TSV.GZ file
        bed_file: Path to BED file
        
    Returns:
        Tuple of validated Path objects
        
    Raises:
        FileNotFoundError: If input files don't exist
    """
    input_path = Path(input_file)
    bed_path = Path(bed_file)
    
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_file}")
    
    if not bed_path.exists():
        raise FileNotFoundError(f"BED file not found: {bed_file}")
    
    logging.info(f"Input file validated: {input_path}")
    logging.info(f"BED file validated: {bed_path}")
    
    return input_path, bed_path


def read_input_data(input_path: Path, chr_col: str, pos_col: str) -> pl.DataFrame:
    """
    Read, validate, deduplicate and sort only the two coordinate columns.
    
    Args:
        input_path: Path to input TSV or TSV.GZ file
        chr_col: Name of chromosome column
        pos_col: Name of position column
        
    Returns:
        Unique coordinates with string chromosomes and Int64 positions
        
    Raises:
        ValueError: If required columns are missing
    """
    logging.info(f"Reading input file: {input_path}")
    
    try:
        if chr_col == pos_col:
            raise ValueError('Chromosome and position columns must be different')

        # Read just the header for useful missing-column errors, without
        # decompressing a large input twice. Detect gzip by magic bytes, as Polars does.
        with input_path.open('rb') as raw:
            compressed = raw.read(2) == b'\x1f\x8b'
            raw.seek(0)
            source = gzip.GzipFile(fileobj=raw) if compressed else raw
            with io.TextIOWrapper(source, encoding='utf-8-sig', newline='') as text:
                # Polars also skips empty lines before the header.
                columns = next((row for row in csv.reader(text, delimiter='\t') if row), [])
        for column in (chr_col, pos_col):
            if column not in columns:
                raise ValueError(f"Column '{column}' not found in input file. "
                                 f"Available columns: {', '.join(columns)}")

        # Project before materialization: payload columns are never loaded or sorted.
        # Explicit string chromosomes also preserve leading zeroes (e.g. '01').
        df = pl.read_csv(
            input_path,
            separator='\t',
            columns=[chr_col, pos_col],
            **{READ_CSV_SCHEMA_KW: {chr_col: STRING_DTYPE, pos_col: pl.Int64}},
            infer_schema_length=10000,
        ).select(chr_col, pos_col)
        
        logging.info(f"Input file loaded: {df.shape[0]:,} rows, {df.shape[1]} columns")
        
        if df.select(
            (pl.col(chr_col).is_null() | (pl.col(chr_col) == '')
             | pl.col(pos_col).is_null() | (pl.col(pos_col) < 1)).any()
        ).item():
            raise ValueError('Chromosomes must be nonempty and positions must be positive integers')

        input_rows = df.height
        df = df.unique(subset=[chr_col, pos_col]).sort([chr_col, pos_col])
        logging.info(f"Unique input loci: {df.height:,} "
                     f"({input_rows - df.height:,} duplicate rows removed)")
        
        return df
        
    except Exception as e:
        logging.error(f"Error reading input file: {e}")
        raise


def create_bedtool_from_dataframe(
    df: pl.DataFrame,
    chr_col: str,
    pos_col: str,
    temp_dir: str = None
) -> BedTool:
    """
    Convert Polars DataFrame to pybedtools BedTool object.
    
    Args:
        df: Polars DataFrame with genomic coordinates
        chr_col: Name of chromosome column
        pos_col: Name of position column
        temp_dir: Temporary directory for intermediate files
        
    Returns:
        BedTool object
    """
    logging.info("Converting input data to BED format...")
    
    # Create BED format: chr, start, end (1-based to 0-based conversion)
    # For single nucleotide positions, start = pos-1, end = pos
    bed_df = df.select([
        pl.col(chr_col).alias('chrom'),
        (pl.col(pos_col) - 1).alias('start'),  # Convert to 0-based
        pl.col(pos_col).alias('end')
    ])
    
    # Write to temporary file
    with tempfile.NamedTemporaryFile(
        mode='w',
        suffix='.bed',
        delete=False,
        dir=temp_dir
    ) as temp_bed:
        bed_df.write_csv(temp_bed.name, separator='\t', **{WRITE_CSV_HEADER_KW: False})
        temp_bed_path = temp_bed.name
    
    logging.debug(f"Temporary BED file created: {temp_bed_path}")
    
    return BedTool(temp_bed_path)


def _sort_bed_ties_by_end(bed_path: Path) -> None:
    """Break start-coordinate ties without changing BEDTools-validated records.

    BEDTools' start-only sort is unstable. For equal starts, zero-length
    features must precede ordinary intervals: their effective start is one
    base earlier, and placing them later can silently lose chromsweep matches.
    Only one equal-start group is buffered; all BED payload fields stay intact.
    """
    with tempfile.NamedTemporaryFile(
        dir=bed_path.parent, prefix='.bed-order-', suffix='.tmp', delete=False,
    ) as temporary:
        temp_path = Path(temporary.name)
    try:
        with bed_path.open('rb') as source, temp_path.open('wb') as output:
            for _, records in groupby(source, key=lambda row: row.split(b'\t', 2)[:2]):
                output.writelines(sorted(records, key=lambda row: int(row.split(b'\t', 3)[2])))
        temp_path.replace(bed_path)
    finally:
        temp_path.unlink(missing_ok=True)


def filter_by_bed(
    input_bedtool: BedTool,
    bed_file: Path,
    include_mode: bool,
    temp_dir: str = None
) -> BedTool:
    """
    Filter genomic loci based on BED file regions.
    
    Args:
        input_bedtool: BedTool object from input data
        bed_file: Path to filter BED file
        include_mode: If True, include overlaps; if False, exclude overlaps
        temp_dir: Directory for this run's sorted BED and intersection files
        
    Returns:
        Filtered BedTool object
    """
    logging.info(f"Loading BED file: {bed_file}")
    # BEDTools' default chromosome ordering matches the string sort above.
    # Keep BEDTools' native handling of BED headers and zero-length intervals.
    sort_options = {}
    intersect_options = {}
    if temp_dir is not None:
        sort_options['output'] = str(Path(temp_dir) / 'regions.sorted.bed')
        intersect_options['output'] = str(Path(temp_dir) / 'filtered.bed')
    filter_bed = BedTool(str(bed_file)).sort(**sort_options)
    _sort_bed_ties_by_end(Path(filter_bed.fn))
    
    if include_mode:
        logging.info("Filtering mode: INCLUDE (keeping loci in BED regions)")
        # Intersect: keep only loci that overlap with BED regions
        # Using sorted=True (chromsweep algorithm) for significantly better performance
        filtered = input_bedtool.intersect(
            filter_bed, u=True, sorted=True, **intersect_options
        )
    else:
        logging.info("Filtering mode: EXCLUDE (keeping loci outside BED regions)")
        # Subtract: keep only loci that don't overlap with BED regions
        # Using sorted=True (chromsweep algorithm) for significantly better performance
        filtered = input_bedtool.intersect(
            filter_bed, v=True, sorted=True, **intersect_options
        )
    
    return filtered


def bedtool_to_dataframe(
    bedtool: BedTool,
    original_df: pl.DataFrame,
    chr_col: str,
    pos_col: str
) -> pl.DataFrame:
    """
    Read filtered BED coordinates in bulk, without Python interval iteration or a join.
    
    Args:
        bedtool: Filtered BedTool object
        original_df: Input coordinates, used for the empty-result schema
        chr_col: Name of chromosome column
        pos_col: Name of position column
        
    Returns:
        Filtered Polars DataFrame with chromosome and 1-based position only
    """
    logging.info("Converting filtered results back to DataFrame...")
    
    if Path(bedtool.fn).stat().st_size == 0:
        logging.warning("No loci passed the filter!")
        return original_df.select(chr_col, pos_col).head(0)

    # BED's exclusive end is the original 1-based position. A is already
    # unique and sorted, and intersect -u/-v preserves its order and multiplicity.
    result_df = pl.read_csv(
        bedtool.fn,
        separator='\t',
        has_header=False,
        quote_char=None,
        columns=[0, 2],
        **{READ_CSV_SCHEMA_KW: {'column_1': STRING_DTYPE, 'column_3': pl.Int64}},
    ).rename({'column_1': chr_col, 'column_3': pos_col})
    
    logging.info(f"Final result: {result_df.shape[0]:,} rows, {result_df.shape[1]} columns")
    
    return result_df


def write_output(df: pl.DataFrame, output_path: Path) -> None:
    """
    Write filtered data to TSV.GZ file.
    
    Args:
        df: Filtered Polars DataFrame
        output_path: Path to output file
    """
    logging.info(f"Writing output to: {output_path}")
    
    try:
        # Follow output symlinks like the original open(output_path, 'wb'), but
        # publish atomically at the resolved target rather than replacing the link.
        destination = output_path.resolve()
        destination.parent.mkdir(parents=True, exist_ok=True)

        # Opening without O_TRUNC preserves content while checking the original
        # write permission. Replacing a file must not bypass a read-only target.
        try:
            target_fd = os.open(destination, os.O_WRONLY)
        except FileNotFoundError:
            existing_mode = None
        else:
            try:
                existing_mode = stat.S_IMODE(os.fstat(target_fd).st_mode)
            finally:
                os.close(target_fd)

        # A private directory protects partial content. Opening the staging file
        # normally respects umask, without changing process-global umask state.
        # The directory is on the destination filesystem for atomic replacement.
        with tempfile.TemporaryDirectory(dir=destination.parent, prefix='.filter-loci-') as staging:
            temp_path = Path(staging) / 'output'
            with temp_path.open('xb') as raw:
                if str(output_path).endswith('.gz'):
                    # Gzip's original filename must be the requested output name,
                    # not the random staging path (used by `gzip -d -N`).
                    with gzip.GzipFile(filename=output_path.name, mode='wb', fileobj=raw) as output:
                        df.write_csv(output, separator='\t', **{WRITE_CSV_HEADER_KW: True})
                else:
                    df.write_csv(raw, separator='\t', **{WRITE_CSV_HEADER_KW: True})
            if existing_mode is not None:
                temp_path.chmod(existing_mode)
            temp_path.replace(destination)
        
        logging.info(f"Output file written successfully: {output_path}")
        
        # Report file size
        file_size = output_path.stat().st_size
        if file_size > 1024 * 1024:
            size_str = f"{file_size / (1024 * 1024):.2f} MB"
        elif file_size > 1024:
            size_str = f"{file_size / 1024:.2f} KB"
        else:
            size_str = f"{file_size} bytes"
        
        logging.info(f"Output file size: {size_str}")
        
    except Exception as e:
        logging.error(f"Error writing output file: {e}")
        raise


def main() -> int:
    """
    Main execution function.
    
    Returns:
        Exit code (0 for success, 1 for failure)
    """
    # Parse arguments
    args = parse_arguments()
    
    # Setup logging
    setup_logging(args.verbose)
    
    logging.info("=" * 80)
    logging.info("Genomic Locus Filtering Tool")
    logging.info("=" * 80)
    
    try:
        # Validate inputs
        input_path, bed_path = validate_inputs(args.input, args.bed)
        
        # Read input data
        df = read_input_data(input_path, args.chr_col, args.pos_col)
        
        # Create temporary directory for intermediate files
        with tempfile.TemporaryDirectory() as temp_dir:
            logging.debug(f"Temporary directory: {temp_dir}")
            
            # Pass explicit output paths rather than mutating pybedtools' global
            # temp directory or cleaning up files owned by other callers.
            # Convert DataFrame to BedTool
            input_bedtool = create_bedtool_from_dataframe(
                df, args.chr_col, args.pos_col, temp_dir
            )
            
            # Filter by BED file
            filtered_bedtool = filter_by_bed(
                input_bedtool,
                bed_path,
                include_mode=args.include,
                temp_dir=temp_dir,
            )
            
            # Convert back to DataFrame
            filtered_df = bedtool_to_dataframe(
                filtered_bedtool,
                df,
                args.chr_col,
                args.pos_col
            )
            
        # Write output
        output_path = Path(args.output)
        write_output(filtered_df, output_path)
        
        # Summary statistics
        logging.info("=" * 80)
        logging.info("Processing Summary:")
        logging.info(f"  Input loci (unique): {df.shape[0]:,}")
        logging.info(f"  Filtered loci: {filtered_df.shape[0]:,}")
        retention = 100 * filtered_df.height / df.height if df.height else 0.0
        logging.info(f"  Retention rate: {retention:.2f}%")
        logging.info("=" * 80)
        logging.info("Processing completed successfully!")
        
        return 0
        
    except Exception as e:
        logging.error(f"Processing failed: {e}", exc_info=args.verbose)
        return 1


if __name__ == "__main__":
    sys.exit(main())
