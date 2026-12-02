import time
from datetime import date
import sys
from pathlib import Path
import argparse

import numpy as np
import polars as pl
import pyarrow as pa
import pyarrow.parquet as pq
from cyvcf2 import Reader

BATCH = 5000  # variants per flush

# output schema
SCHEMA = pa.schema([
    ("chrom", pa.string()), ("start", pa.int64()), ("end", pa.int64()),
    ("locus_id", pa.string()), ("motif", pa.string()),
    ("sample", pa.string()), ("AT_len_all1", pa.float32()),
    ("AT_len_all2", pa.float32()), ("gt", pa.string()), 
    ("depth", pa.float32()), ("allele_range", pa.string()),
    ("outlier_len", pa.string()),  # if OL not in header, read as string
    #("outlier_len", pa.float32()), 
])



def alignSampleData(sample_names: list, meta_df: pl.DataFrame):
    # one metadata row per VCF sample, in VCF order, nulls where unmatched
    aligned_df = (
        pl.DataFrame({"sample_mod": sample_names})
        .join(meta_df, on="sample_mod", how="left", maintain_order="left")
    )

    # duplicate metadata rows would add rows and misalign the take indices
    if aligned_df.height != len(sample_names):
        print("ERROR: Sample data has duplicate sample IDs.\n")
        sys.exit(1)

    # VCF samples with no metadata row
    anti_smp_ht = len(set(sample_names) - set(meta_df["sample_mod"].to_list()))

    return aligned_df.drop("sample_mod").to_arrow(), anti_smp_ht


def flush(buffer: dict, writer: pq.ParquetWriter, sample_arrow: pa.Array, meta_arrow: pa.Table):
    n_samples = len(sample_arrow)
    n_variants = len(buffer["chrom"])

    # row -> variant and row -> sample positions, used by Arrow take
    variant_index = np.repeat(np.arange(n_variants), n_samples)
    sample_index = np.tile(np.arange(n_samples), n_variants)

    # expand per-variant fields to one row per variant-sample pair
    tbl = pa.table({
        "chrom": pa.array(buffer["chrom"]).take(variant_index),
        "start": np.repeat(np.array(buffer["start"], dtype=np.int64), n_samples),
        "end": np.repeat(np.array(buffer["end"], dtype=np.int64), n_samples),
        "locus_id": pa.array(buffer["locus_id"]).take(variant_index),
        "motif": pa.array(buffer["motif"]).take(variant_index),
        "sample": sample_arrow.take(sample_index),
        "AT_len_all1": np.concatenate(buffer["al1"]),
        "AT_len_all2": np.concatenate(buffer["al2"]),
        "gt": np.concatenate(buffer["gt"]),
        "depth": np.concatenate(buffer["depth"]),
        "allele_range": np.concatenate(buffer["allele_range"]),
        "outlier_len": np.concatenate(buffer["outlier_len"]),
        #"smp-red":np.concatenate(buffer["smp-red"]),
        # "seq":np.concatenate(buffer["seq"]),
        # "ref":np.concatenate(buffer["ref"]),
        # "seq-type":np.concatenate(buffer["seq-type"]),
        # "lsk":np.concatenate(buffer["lsk"]),
        # "base-call":np.concatenate(buffer["base-call"]),
    }, schema=SCHEMA)

    # per-sample metadata expanded to one row per variant-sample pair
    meta_rows = meta_arrow.take(sample_index)
    tbl = pa.Table.from_arrays(tbl.columns + meta_rows.columns,
                               names=tbl.column_names + meta_rows.column_names)
    writer.write_table(tbl)

    for key in buffer:
        buffer[key].clear()
    return tbl.num_rows


def format_gt(g):
    g = g.array().astype(np.int64)

    # encode each (allele_1, allele_2, phased) triple as one int
    base = g[:, :2].max() + 2
    codes = ((g[:, 0] + 1) * base + (g[:, 1] + 1)) * 2 + (g[:, 2] == 1)
    unique_codes, inverse = np.unique(codes, return_inverse=True)

    # format each distinct genotype once
    unique_strings = []
    for code in unique_codes:
        phased, rest = code % 2, code // 2
        allele_1, allele_2 = rest // base - 1, rest % base - 1
        unique_strings.append(
            f"{'.' if allele_1 < 0 else allele_1}{'|' if phased else '/'}{'.' if allele_2 < 0 else allele_2}"
        )
    return np.array(unique_strings)[inverse]


def prepSampleData(smp_path: Path | str, smpl_info_cols = None) -> pl.DataFrame:
    try:
        smp_df = pl.read_csv(smp_path, separator="\t", infer_schema_length=None)
    except FileNotFoundError:
        print(f"ERROR: Could not find '{smp_path}'\n")
        sys.exit(1)

    # create key col where sample names that start with nm are changed to gm
    smp_df = smp_df.with_columns(
        pl.col("sample").str.replace("^NA", "GM")
        .alias("sample_mod")
    )

    if smpl_info_cols:
        smp_df = smp_df[["sample_mod", *smpl_info_cols]]
    else:
        smp_df = smp_df.drop("sample")
    return smp_df


def procVCF(path: Path, out_path: Path, meta_df: pl.DataFrame | None = None):
    n_rows = 0
    # per-batch buffer, one entry per variant
    buffer = {key: [] for key in ("chrom", "start", "end", "locus_id", "motif",
                                  "al1", "al2", "gt", "depth", "allele_range", "outlier_len",
                                  )}
    # Handles start as None so finally can close only what was opened
    rdr = None
    writer = None

    try: 
        # Open file using cyvcf2 Reader, threads parallelize bgzf decompression
        rdr = Reader(str(path), threads=4)

        # Sample names come from the VCF header
        samples = np.array(rdr.samples)
        # Split into at most 5 parts, pad short names with empty strings
        samples_split = np.array([
            (name.split("-", 5) + [""] * 6)[:6] for name in samples
        ])
        
        n_samples = len(samples)

        # built once, reused every flush
        sample_arrow = pa.array(samples_split[:, 0])

        # metadata aligned to the sample, empty when there is none
        if meta_df is None:
            meta_arrow, anti_smp_ht = pa.table({}), 0
        else:
            meta_arrow, anti_smp_ht = alignSampleData(list(samples_split[:, 0]), meta_df)

        # output schema is base cols plus metadata cols
        writer = pq.ParquetWriter(out_path, pa.schema(list(SCHEMA) + list(meta_arrow.schema)), compression="zstd")

        for variant_count, variant in enumerate(rdr, 1):
            # Allele lens from 2nd format key(AL), (n_samples, k) array
            lens = variant.format(variant.FORMAT[1]).astype(np.float32)

            # Missing values are negative sentinels (or NaN)
            lens[lens < 0] = np.nan

            # Pad haploid calls to two alleles
            if lens.shape[1] == 1:
                lens = np.column_stack([lens, np.full(n_samples, np.nan, np.float32)])
            
            #start_pos = variant.INFO.get('START')  # read once, reused for region string
            start_pos = variant.POS - 1

            # MOTIF from INFO, "" if absent
            motif = variant.INFO.get("MOTIF")
            if motif is None:
                motif = ""
            elif isinstance(motif, (tuple, list)):
                motif = ",".join(motif)

            region = f"{variant.CHROM}-{start_pos}-{variant.end}"  # chr-start-end
            if motif:
                region = f"{region}-{motif}"  # motif when present

            # AR is a string field, "" when absent from the record
            allele_range = variant.format("AR")
            if allele_range is None:
                allele_range = np.full(n_samples, "")

            # OL not in header, read as string, "" when absent from the record
            outlier_len = variant.format("OL")
            if outlier_len is None:
                outlier_len = np.full(n_samples, "")

            buffer["chrom"].append(variant.CHROM)
            buffer["start"].append(start_pos)
            buffer["end"].append(variant.end) 
            buffer["locus_id"].append(region)
            buffer["motif"].append(motif)
            buffer["al1"].append(lens[:, 0])
            buffer["al2"].append(lens[:, 1])
            buffer["gt"].append(format_gt(variant.genotype))
            buffer["depth"].append(readNumericFormat(variant, "DP", n_samples))
            #buffer["outlier_len"].append(readNumericFormat(variant, "OL", n_samples))
            buffer["outlier_len"].append(outlier_len)
            buffer["allele_range"].append(allele_range)

            if variant_count % BATCH == 0:
                n_rows += flush(buffer, writer, sample_arrow, meta_arrow)
                print(f"\rVariants scanned : {variant_count}", end="", flush=True)

        # write remaining variants
        if buffer["chrom"]:
            n_rows += flush(buffer, writer, sample_arrow, meta_arrow)

        # Return row count and samples with no metadata
        return n_rows, anti_smp_ht

    finally:
        if writer is not None:
            writer.close()
        if rdr is not None:
            rdr.close()


def readNumericFormat(variant, key: str, n_samples: int) -> np.ndarray:
    values = variant.format(key)

    # field absent from this record
    if values is None:
        return np.full(n_samples, np.nan, np.float32)

    # first value per sample, missing sentinels to NaN
    values = values.astype(np.float32)[:, 0]
    values[values < 0] = np.nan
    return values


if __name__ == "__main__":
    # start timer
    stime = time.perf_counter()
    dt = date.today().strftime("%Y%m%d")

    # parse paths
    parser = argparse.ArgumentParser()
    parser.add_argument("--out_path", type=Path, default=f"stacked_vcf-data_{dt}.parquet")
    parser.add_argument("--vcf_path", type=Path, default=f"")
    parser.add_argument("--samp_path", type=Path, default="../../../data/1kg_ont_500_summary_at.tsv") #default=None

    parser.add_argument("--no_meta", action="store_true", default=False)
    args = parser.parse_args()

    VCF_PATH = args.vcf_path
    OUT_PATH = args.out_path#.parent / (Path(args.out_path.stem).stem + f"_{dt}" + ".parquet")

    #smpl_info_cols = ["Sex", "Population name", "Superpopulation name"]

    # load sample data
    meta_df = prepSampleData(args.samp_path) if args.samp_path else None#, smpl_info_cols)

    # stream the merged vcf to parquet in batches
    print(f"\rScanning merged VCF...")
    result = procVCF(VCF_PATH, OUT_PATH, meta_df)

    if result is None:
        sys.exit(1)

    n_rows, anti_smp_ht = result

    print("\nFinalizing outputs...\n")

    # end timer & get runtime
    etime = time.perf_counter()
    rtime = etime - stime

    # run summary
    print("\n      ---Merge Complete---\n")
    #print(num_ids)
    print(f"Runtime                   : {rtime:.5}s")
    print(f"File rows                 : {n_rows}")
    if meta_df is not None:
        print(f"Samples w/ no match      : {anti_smp_ht}")
    print(f"Merged output file        : {OUT_PATH}")