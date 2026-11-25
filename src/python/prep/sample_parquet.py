import argparse
import random
import gzip
import time
import os
#import psutil

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq


SEED = 42

def parse_args():
    parser = argparse.ArgumentParser(
        description="Sample loci from a parquet file, optionally restricted to a BED file."
    )
    parser.add_argument("--parquet_path", default=r"", help="Input parquet file or directory")
    parser.add_argument("--out_path", default=r"/projects/garner1@xsede.org/dashnow_lab/1k_tr_paper/data/stacked_sampled.parquet", help="Output parquet file")
    parser.add_argument("--locus-col", default="locus_id", help="Column holding the locus")
    parser.add_argument("--n-loci", type=int, default=100000, help="Max loci to sample")
    parser.add_argument("--bed", default=None, help="BED file; keep only loci fully inside its regions")
    return parser.parse_args()


def load_bed(bed_path):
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
 
 
def main():
    stime = time.perf_counter()
    args = parse_args()
    #process = psutil.Process(os.getpid())
 
    dataset = ds.dataset(args.parquet_path, format="parquet")
 
    # Restrict to loci that exactly match a BED line
    if args.bed:
        sampled_loci = load_bed(args.bed)
    else:

        # stream only the locus column, accumulate unique values in Arrow
        unique_chunks = []
        for batch_index, batch in enumerate(dataset.to_batches(columns=[args.locus_col])):
            unique_chunks.append(pc.unique(batch[args.locus_col]))
            # Compact every 100 batches so duplicates don't pile up
            if batch_index % 100 == 99:
                unique_chunks = [pc.unique(pa.chunked_array(unique_chunks))]
        unique_loci = pc.unique(pa.chunked_array(unique_chunks))

        # Sort before sampling so the result reproducible
        sorted_loci = unique_loci.take(pc.sort_indices(unique_loci))
        n_loci = min(args.n_loci, len(sorted_loci))

        sample_indices = random.Random(SEED).sample(range(len(sorted_loci)), n_loci)
        sampled_loci = sorted_loci.take(pa.array(sample_indices)).to_pylist()
   
    # stream filtered rows straight to disk
    scanner = dataset.scanner(filter=pc.field(args.locus_col).isin(pa.array(sampled_loci)),)
    with pq.ParquetWriter(args.out_path, dataset.schema) as writer:
        for batch_index, batch in enumerate(scanner.to_batches()):          
            if batch_index % 100 == 0:
                print(
                    f"\rbatch {batch_index}: rows={batch.num_rows} "
                    f"nbytes={batch.nbytes / 1e6:.1f} MB "
                    f"arrow_alloc={pa.total_allocated_bytes() / 1e9:.2f} GB   ",
                    #f"rss={process.memory_info().rss / 1e9:.2f} GB",
                    end="",
                    flush=True,
                )
            if batch.num_rows:
                writer.write_batch(batch)

    etime = time.perf_counter()
    rtime = etime - stime

    print("\n---Sampling Complete---")
    #print(num_ids)
    print(f"Runtime : {rtime:.5}s")
    print(f"Output  : {args.out_path}")

 
 
if __name__ == "__main__":
    main()
