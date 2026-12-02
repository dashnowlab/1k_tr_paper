import argparse
import random
import gzip
import time
import os

import polars as pl


SEED = 42

def parseArgs():
    parser = argparse.ArgumentParser(
        description="Sample loci from a parquet file, optionally restricted to a BED file."
    )
    parser.add_argument("--parquet_path", default=r"", help="Input parquet file or directory")
    parser.add_argument("--out_path", default=r"/projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_sampled.parquet", help="Output parquet file")
    parser.add_argument("--locus-col", default="locus_id", help="Column holding the locus")
    parser.add_argument("--n-loci", type=int, default=100000, help="Max loci to sample")
    parser.add_argument("--bed", default=None, help="BED file; keep only loci fully inside its regions")
    parser.add_argument("--var_data", default=None, help="BED file; keep only loci fully inside its regions")
    parser.add_argument("--motif_length", type=int, default=None, help="Motif length to keep when ranking by variability (used with --var_data)")
    parser.add_argument("--motif_op", choices=["eq", "gt", "lt"], default="gt", help="Comparison applied to --motif_length (eq, gt, lt, ge, le)")
    parser.add_argument("--depth", type=float, default=None, help="Keep rows where depth is greater this value")
    parser.add_argument("--outlier_length", type=float, default=None, help="Keep rows where outlier length equals this value")
    parser.add_argument("--allele_range", type=float, default=None, help="Keep rows where allele range equals this value")
    
    return parser.parse_args()


def loadBed(bed_path):
    """Return the set of locus IDs, one per BED line."""
    bed_loci = set()
    locus_id_index = None  # Column index of locus_id, if the header has one
    with gzip.open(bed_path, "rt", encoding="utf-8") as bed_file:
        for line in bed_file:
            fields = line.split()

            if "locus_id" in fields:
                locus_id_index = fields.index("locus_id")
                continue

            # Skip blanks and header lines
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue

            # Load the locus_id column directly when the header has one
            if locus_id_index is not None:
                bed_loci.add(fields[locus_id_index])
                continue

            chrom, start, end, motif = fields[:4]
            bed_loci.add(f"{chrom}:{start}-{end}")
            #bed_loci.add(f"{chrom}-{start}-{end}-{motif}")

    return bed_loci


def getRand(args):
    # stream only the locus column and keep the unique values
    unique_loci = (
        pl.scan_parquet(args.parquet_path)
        .select(args.locus_col)
        .unique()
        .sort(args.locus_col)  # Sort before sampling so the result is reproducible
        .collect(engine="streaming")
        .get_column(args.locus_col)
        .to_list()
    )

    n_loci = min(args.n_loci, len(unique_loci))
    return random.Random(SEED).sample(unique_loci, n_loci)


def buildFilters(args):
    """Return a polars expression for every filter that has a value set."""
    filter_expressions = []

    if args.motif_length is not None:
        # Map the CLI choice to a polars comparison on motif_length
        motif_filters = {
            "eq": pl.col("motif_length") == args.motif_length,
            "gt": pl.col("motif_length") > args.motif_length,
            "lt": pl.col("motif_length") < args.motif_length,
        }
        filter_expressions.append(motif_filters[args.motif_op])
    if args.depth is not None:
        filter_expressions.append(pl.col("depth") == args.depth)
    if args.outlier_length is not None:
        filter_expressions.append(pl.col("outlier_length") == args.outlier_length)
    if args.allele_range is not None:
        filter_expressions.append(pl.col("allele_range") == args.allele_range)

    return filter_expressions


def rankVariability(args):

    qurey = (
        pl.scan_csv(args.var_data, 
                    separator="\t", 
                    null_values=["NA", "."],
                    schema_overrides={"cn_variance": pl.Float32},
                    infer_schema_length=100000)
        .filter(*buildFilters(args))
        .with_columns(pl.col("cn_variance").fill_nan(None).rank("ordinal", descending=True).alias("variability_rank"))
        .filter(pl.col("variability_rank").is_not_null())
        .sort("variability_rank")#, nulls_last=True)
        .select("locus_id")
        .collect()
    )

    # return top n loci
    n_loci = min(args.n_loci, len(qurey))
    return set(qurey["locus_id"].head(n_loci))

 
def main():
    stime = time.perf_counter()
    args = parseArgs()

    print("Prepping filter...")
    if args.bed:
        sampled_loci = loadBed(args.bed) # restrict to loci that exactly match a BED line
    elif args.var_data:
        sampled_loci = rankVariability(args)
    else:
        sampled_loci = getRand(args)

    # stream filtered rows straight to disk
    print("Sinking Outputs...")
    loci_frame = pl.LazyFrame({args.locus_col: list(sampled_loci)})
    (
        pl.scan_parquet(args.parquet_path)
        .join(loci_frame, on=args.locus_col, how="semi")
        .sink_parquet(args.out_path, row_group_size=100000)
    )

    etime = time.perf_counter()
    rtime = etime - stime

    print("\n---Sampling Complete---")
    print(f"Runtime : {rtime:.5}s")
    print(f"Output  : {args.out_path}")

 
 
if __name__ == "__main__":
    main()
