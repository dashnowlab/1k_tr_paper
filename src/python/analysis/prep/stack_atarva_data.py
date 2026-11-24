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

# output schema, shared by every batch
SCHEMA = pa.schema([
    ("chrom", pa.string()), ("start", pa.int64()), ("end", pa.int64()),
    ("referenceregion", pa.string()), ("motif", pa.string()),
    ("sample", pa.string()), ("AT_len_all1", pa.float32()),
    ("AT_len_all2", pa.float32()), ("gt", pa.string()), 
    #("smp-red", pa.string()), #("seq", pa.string()), ("ref", pa.string()),
    # ("seq-type", pa.string()), ("lsk", pa.string()), ("base-call", pa.string()),
])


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


def mergeSampleData(raw_path: Path, out_path: Path, smp_flt_df: pl.DataFrame, samples: list):
    try:
        # lazy join, streamed to disk so the long table is never held in memory
        (
            pl.scan_parquet(raw_path)
            .join(smp_flt_df.lazy(), left_on="sample", right_on="sample_mod", how="left", maintain_order="left")
            .sink_parquet(out_path, compression="zstd")
        )

        # VCF samples with no metadata row
        anti_smp_ht = len(set(samples) - set(smp_flt_df["sample_mod"].to_list()))
    except Exception as e:
        print(f"ERROR: Failed to merge sample data. {e}\n")
        sys.exit(1)

    return anti_smp_ht


def flush(buffer: dict, writer: pq.ParquetWriter):
    # samples per variant, taken from the buffered sample arrays
    n_samples = len(buffer["sample"][0])

    # expand per-variant fields to one row per variant-sample pair
    tbl = pa.table({
        "chrom": np.repeat(buffer["chrom"], n_samples),
        "start": np.repeat(np.array(buffer["start"], dtype=np.int64), n_samples),
        "end": np.repeat(np.array(buffer["end"], dtype=np.int64), n_samples),
        "referenceregion": np.repeat(buffer["referenceregion"], n_samples),
        "motif": np.repeat(buffer["motif"], n_samples),
        "sample": np.concatenate(buffer["sample"]),
        "AT_len_all1": np.concatenate(buffer["al1"]),
        "AT_len_all2": np.concatenate(buffer["al2"]),
        "gt": np.concatenate(buffer["gt"]),
        #"smp-red":np.concatenate(buffer["smp-red"]),
        # "seq":np.concatenate(buffer["seq"]),
        # "ref":np.concatenate(buffer["ref"]),
        # "seq-type":np.concatenate(buffer["seq-type"]),
        # "lsk":np.concatenate(buffer["lsk"]),
        # "base-call":np.concatenate(buffer["base-call"]),
    }, schema=SCHEMA)
    writer.write_table(tbl)

    for key in buffer:
        buffer[key].clear()
    return tbl.num_rows


def format_gt(g):
    g = g.array()
    allele_1 = np.where(g[:, 0] < 0, ".", g[:, 0].astype(str))
    allele_2 = np.where(g[:, 1] < 0, ".", g[:, 1].astype(str))
    sep = np.where(g[:, 2] == 1, "|", "/")
    return np.char.add(np.char.add(allele_1, sep), allele_2)


def procVCF(path: Path, out_path: Path):
    n_rows = 0
    # per-batch buffer, one entry per variant
    buffer = {key: [] for key in ("chrom", "start", "end", "referenceregion", "motif",
                                  "sample", "al1", "al2", "gt", #"smp-red",
                                  #"seq", "ref", "seq-type", "lsk", "base-call"
                                  )}
    # Handles start as None so finally can close only what was opened
    rdr = None
    writer = None

    try: 
        # Open file using cyvcf2 Reader, threads parallelize bgzf decompression
        rdr = Reader(str(path), threads=4)
        writer = pq.ParquetWriter(out_path, SCHEMA, compression="zstd")

        # Sample names come from the VCF header
        samples = np.array(rdr.samples)
        # Split into at most 5 parts, pad short names with empty strings
        samples_split = np.array([
            (name.split("-", 5) + [""] * 6)[:6] for name in samples
        ])
        
        n_samples = len(samples)

        for variant_count, variant in enumerate(rdr, 1):
            # Allele lens from 2nd format key, (n_samples, k) array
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

            region = f"{variant.CHROM}:{start_pos}-{variant.end}"  # chr:start-end
            if motif:
                region = f"{region};{motif}"  # append motif only when present

            buffer["chrom"].append(variant.CHROM)
            buffer["start"].append(start_pos)
            buffer["end"].append(variant.end) 
            buffer["referenceregion"].append(region)
            buffer["motif"].append(motif) # chr:start-end
            buffer["sample"].append(samples_split[:, 0]) 
            buffer["al1"].append(lens[:, 0])
            buffer["al2"].append(lens[:, 1])
            buffer["gt"].append(format_gt(variant.genotype))
            #buffer["smp-red"].append(samples_split[:, 0])
            # buffer["seq"].append(samples_split[:, 1])
            # buffer["ref"].append(samples_split[:, 2])
            # buffer["seq-type"].append(samples_split[:, 3])
            # buffer["lsk"].append(samples_split[:, 4])
            # buffer["base-call"].append(samples_split[:, 5])

            if variant_count % BATCH == 0:
                n_rows += flush(buffer, writer)
                print(f"\rVariants scanned : {variant_count}", end="", flush=True)

        # write remaining variants
        if buffer["chrom"]:
            n_rows += flush(buffer, writer)

        # Return row count and sample names
        return n_rows, list(samples_split[:, 0])

    finally:
        if writer is not None:
            writer.close()
        if rdr is not None:
            rdr.close()


if __name__ == "__main__":
    # start timer
    stime = time.perf_counter()
    dt = date.today().strftime("%Y%m%d")

    # parse paths
    parser = argparse.ArgumentParser()
    parser.add_argument("--out_path", type=Path, default=f"/scratch/alpine/garner1@xsede.org/ls-expr/output/stacked_1kgp_477S_{dt}.parquet")
    parser.add_argument("--vcf_path", type=Path, default=f"../data/1kg_ont_500_summary.tsv")
    parser.add_argument("--samp_path", type=Path, default="")

    parser.add_argument("--no_meta", action="store_true", default=False)
    args = parser.parse_args()

    VCF_PATH = args.vcf_path
    OUT_PATH = args.out_path#.parent / (Path(args.out_path.stem).stem + f"_{dt}" + ".parquet")

    # without metadata the raw file is the final output
    RAW_PATH = OUT_PATH if args.no_meta else OUT_PATH.with_name(OUT_PATH.stem + "_nometa.parquet")

    #smpl_info_cols = ["Sex", "Population name", "Superpopulation name"]

    # stream the merged vcf to parquet in batches
    print(f"\rScanning merged VCF...")
    result = procVCF(VCF_PATH, RAW_PATH)

    if result is None:
        sys.exit(1)

    n_rows, samples = result

    print("\nFinalizing outputs...\n")

    # add sample data
    if not args.no_meta:
        smp_flt_df = prepSampleData(args.samp_path)#, smpl_info_cols)
        anti_smp_ht = mergeSampleData(RAW_PATH, OUT_PATH, smp_flt_df, samples)

        # raw file is no longer needed
        RAW_PATH.unlink()

    # end timer & get runtime
    etime = time.perf_counter()
    rtime = etime - stime

    # run summary
    print("\n      ---Merge Complete---\n")
    #print(num_ids)
    print(f"Runtime                   : {rtime:.5}s")
    print(f"File rows                 : {n_rows}")
    if not args.no_meta:
        print(f"Samples w/ no match      : {anti_smp_ht}")
    print(f"Merged output file        : {OUT_PATH}") 