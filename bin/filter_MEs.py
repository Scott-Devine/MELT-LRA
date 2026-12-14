#!/usr/bin/env python3

# Filter MEI CSV file

import argparse
import csv
import gzip
import os
import re
import sys

# ------------------------------------------------------
# Globals
# ------------------------------------------------------

CSV_HEADER = None
DEBUG = False

# increase CSV max field size
csv.field_size_limit(256 * 1024 * 1024)

ME_LENGTHS = {
    'ALU': 281,
    'SVA': 1316,
    'SVA_A': 1387,
    'SVA_F': 1375,
    'LINE1': 6019,
    'HERV_K': 9472,
    'HERV_K_Solo_LTR': 968
}

# consider full length if within this many bp of reference sequence length 
MAX_FULL_LENGTH_BP_DIFF = 50

# ------------------------------------------------------
# logging
# ------------------------------------------------------

def fatal(msg):
    sys.stderr.write("FATAL - " + msg + "\n")
    sys.exit(1)

def info(msg):
    sys.stderr.write("INFO - " + msg + "\n")

def debug(msg):
    if DEBUG:
        sys.stderr.write("DEBUG - " + msg + "\n")

def warn(msg):
    sys.stderr.write("WARN - " + msg + "\n")


# ------------------------------------------------------
# main()
# ------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description='Filter CSV output from find_MEs.py')
    parser.add_argument('--csv', required=True, help='Path to CSV file to filter.')
    parser.add_argument('--ME_types', required=True, help='Comma-delimited list of ME types to include in the output.')
    parser.add_argument('--require_full_length', required=False, action=argparse.BooleanOptionalAction, help=f'Whether to output full-length MEs only (within {MAX_FULL_LENGTH_BP_DIFF} bp of ref length).')
    parser.add_argument('--min_bp', required=False, type=int, help=f'Minimum insertion length in bp.')
    parser.add_argument('--max_bp', required=False, type=int, help=f'Maximum insertion length in bp.')
    args = parser.parse_args()

    global CSV_HEADER

    me_types = { mt for mt in args.ME_types.split(',') } 
    
    lnum = 0
        
    with open(args.csv, 'r') as ifh:
        cr = csv.reader(ifh, delimiter=',')

        for row in cr:
            lnum += 1

            (samples, chrom, pos, strand, ME, pct_ME, pct_id, pct_cov, iseq,
             left_flank_seq, right_flank_seq, TSD_seq,
             polyX_coords, ME_coords, insertion_coords, match_string,
             ME_family, ME_subfamily, ME_start, ME_stop, ME_num_diag_matches, ME_num_diffs, ME_diffs,
             overlapping_annots, genotype, hap1_region, hap2_region) = row

            # header line
            if chrom == 'chrom':
                if CSV_HEADER is None:
                    CSV_HEADER = []
                    CSV_HEADER.extend(row)
                    sys.stdout.write(",".join(row) + "\n")
                continue

            # MEI line
            
            # check filters
            if ME not in me_types:
                continue

            # require full length (more or less)
            if args.require_full_length:
                ref_len = ME_LENGTHS[ME]
                mei_len = len(iseq)
                diff = abs(mei_len - ref_len)
                debug(f"insertion_len={mei_len} ref_len={ref_len} diff={diff}")
                if diff > MAX_FULL_LENGTH_BP_DIFF:
                    continue

            if args.min_bp is not None:
                mei_len = len(iseq)
                if mei_len < args.min_bp:
                    continue

            if args.max_bp is not None:
                mei_len = len(iseq)
                if mei_len > args.max_bp:
                    continue

            sys.stdout.write(",".join(row) + "\n")


if __name__ == '__main__':
    main()
