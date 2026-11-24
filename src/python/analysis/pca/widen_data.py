from pathlib import Path
from datetime import date
import time
import sys
import gzip

import polars as pl
import numpy as np

"""
Author: GA
Description: widens long form data using numpy while keeping 
id label columns
"""

def widenFast(in_df: pl.DataFrame, id_col: str, on_col: str, 
               vals: str, on_cats: pl.Series | None = None) -> pl.DataFrame:
    df = in_df.select([id_col, on_col, vals]).with_columns(
        pl.col(vals).cast(pl.Float64)
    )

    # get unique categories independently — no categorical casting
    id_cats = df[id_col].unique().sort()

    # shared on_col categories keep columns aligned across chunks
    if on_cats is None:
        on_cats = df[on_col].unique().sort()

    # build lookup dicts for position indices
    id_map = {v: i for i, v in enumerate(id_cats)}
    on_map = {v: i for i, v in enumerate(on_cats)}

    # get raw values as python lists
    id_vals = df[id_col].to_list()
    on_vals = df[on_col].to_list()
    vals_arr = df[vals].to_numpy()

    # rows = samples (id_col), columns = on_col
    arr = np.full((len(id_cats), len(on_cats)), np.nan, dtype=np.float32)
    
    for i in range(len(vals_arr)):
        arr[id_map[id_vals[i]], on_map[on_vals[i]]] = vals_arr[i]

    # columns are on_col
    wdf = pl.DataFrame(arr, schema=on_cats.to_list())
    
    # insert sample id as first column
    wdf = wdf.insert_column(0, id_cats.alias(id_col))

    return wdf


def readData(data_path: str, cols: list, filter_chr: list[str] = [], 
               on_col = "sample", lazy: bool = False): #val_cols: list[str] = [],
    
    # build lazy query, parquet or tsv by file extension
    if Path(data_path).suffix.lower() == ".parquet":
        lf = pl.scan_parquet(data_path)
    else:
        lf = pl.scan_csv(data_path, separator="\t", infer_schema_length=0)

    lf = lf.select(cols)

    # parquet is typed; cast non-value cols to string to match the tsv path
    # if Path(data_path).suffix.lower() == ".parquet":
    #     lf = lf.with_columns(
    #         pl.col([col for col in cols if col not in val_cols]).cast(pl.String)
    #     )

    lf = lf.filter(pl.col(on_col) != "null")

    # filter rows by chromosome if specified
    if filter_chr:
        lf = lf.filter(
            pl.any_horizontal(
                pl.col(cols[1]).str.to_lowercase().str.starts_with(chrm.lower())
                for chrm in filter_chr
            )
        )

    # stream mode keeps the query lazy
    if lazy:
        return lf

    df = lf.collect()

    return df


def handleMultCols(in_df: pl.DataFrame, id_col: str, on_col: str, 
                   vals: list, method: "str", on_cats: pl.Series | None = None):
    #reformat vals for clean file naming outputs
    val_name = f"{"-".join(vals)}"

    # handle all single column aggregate options
    if method == "min":
        val_name = val_name + "-min"
        in_df = in_df.with_columns(pl.min_horizontal(vals).alias(val_name))
    elif method == "sum":
        val_name = val_name + "-sum"
        in_df = in_df.with_columns(pl.sum_horizontal(vals).alias(val_name))
    else: # default handling method is max aggregation
        val_name = val_name + "-max"
        in_df = in_df.with_columns(pl.max_horizontal(vals).alias(val_name))

    wide_df = widenFast(in_df=in_df, id_col=id_col, on_col=on_col, vals=val_name, on_cats=on_cats)

    return wide_df, val_name


def joinLabels(wide_df: pl.DataFrame, long_df: pl.DataFrame, 
                id_col: str, lbls: list) -> pl.DataFrame:

    # join labels to wide df
    label_df = long_df.unique(subset=id_col, keep="first").select([id_col, *lbls])
    wide_df = wide_df.join(label_df, on=id_col, how="left")

    # reorder: id, labels, then everything else
    other_cols = [c for c in wide_df.columns if c not in [id_col, *lbls]]
    return wide_df.select([id_col, *lbls, *other_cols])


def widenChunk(long_df: pl.DataFrame, id_col: str, on_col: str,
                values: list, val_handling: str, lbls: list,
                on_cats: pl.Series | None = None, all_val: str | None = None):
    # shared by widenStream (one chunk) and widenMemory (whole table)
    if all_val is not None:

        value_name = "-".join(values)
        wide_df = widenFast(in_df=long_df, id_col=id_col, on_col=on_col, vals=all_val, on_cats=on_cats)
        wide_df = wide_df.with_columns(pl.lit(all_val).alias("value_type"))  # track which value
   
    elif len(values) > 1:
        wide_df, value_name = handleMultCols(long_df,
                                    id_col,
                                    on_col,
                                    values,
                                    method=val_handling,
                                    on_cats=on_cats)
    else:
        value_name = values[0]
        wide_df = widenFast(in_df=long_df, id_col=id_col, 
                            on_col=on_col, vals=value_name, on_cats=on_cats)

    wide_df = joinLabels(wide_df, long_df, id_col, lbls)

    return wide_df, value_name


def widenStream(lazy_df: pl.LazyFrame, id_col: str, on_col: str, 
                 values: list, val_handling: str, lbls: list, 
                 chunk_size: int, tmp_path: Path):
    # cast values to floats lazily
    lazy_df = lazy_df.with_columns(pl.col(values).cast(pl.Float64))

    # global categories so every chunk shares the same rows order and columns
    id_cats = lazy_df.select(pl.col(id_col).unique().sort()).collect(engine="streaming")[id_col]
    on_cats = lazy_df.select(pl.col(on_col).unique().sort()).collect(engine="streaming")[on_col]
    print(f"[widen] Unique ids: {len(id_cats)} | Unique on values: {len(on_cats)}")

    # "all" writes one full pass per value, otherwise a single pass
    is_all = val_handling == "all" and len(values) > 1
    passes = [[val] for val in values] if is_all else [values]
    num_chunks = -(-len(id_cats) // chunk_size)

    total_rows = 0
    num_cols = 0
    value_name = None
    write_header = True

    # each chunk is written as it finishes, so only one chunk is in memory
    with gzip.open(tmp_path, "wb", compresslevel=6) as gz_file:
        for pass_vals in passes:
            for chunk_idx, start in enumerate(range(0, len(id_cats), chunk_size)):
                print(f"\r[widen] Processing {pass_vals} chunk {chunk_idx + 1}/{num_chunks}", end="")
                chunk_ids = id_cats.slice(start, chunk_size)

                # all rows of an id land in the same chunk
                # long_df = (
                #     lazy_df.filter(pl.col(id_col).is_in(chunk_ids.implode()))
                #     .select([id_col, on_col, *lbls, *pass_vals])
                #     .collect(engine="streaming")
                # )

                long_df = (
                    lazy_df.filter(pl.col(id_col).is_in(chunk_ids.implode()))
                    .select([id_col, on_col, *lbls, *pass_vals])
                    .unique(subset=[id_col, on_col], maintain_order=False)
                    .collect(engine="streaming")
                )

                # duplicates always sit inside one chunk, so check per chunk
                dupe_check = long_df.select([id_col, on_col]).is_duplicated().sum()

                if dupe_check:
                    print(f"ERROR {dupe_check} duplicate ID + ON combinations detected.")
                    long_df.filter(pl.col(id_col).is_duplicated().over([id_col, on_col])).write_csv("dupes.tsv", separator="\t")
                    gz_file.close()
                    tmp_path.unlink()
                    exit()

                wide_df, value_name = widenChunk(long_df,
                                                 id_col,
                                                 on_col,
                                                 values,
                                                 val_handling,
                                                 lbls,
                                                 on_cats=on_cats,
                                                 all_val=pass_vals[0] if is_all else None)

                # header only on the first chunk
                wide_df.write_csv(gz_file, separator="\t", include_header=write_header)
                write_header = False

                total_rows += wide_df.height
                num_cols = wide_df.width
    print()
    return (total_rows, num_cols), value_name


def widenMemory(long_df: pl.DataFrame, id_col: str, on_col: str,
                 values: list, val_handling: str, lbls: list):
    # tsv path reads every column as a string, so cast values to floats first
    long_df = long_df.with_columns(pl.col(values).cast(pl.Float64))

    dupe_check = long_df.select([id_col, on_col]).is_duplicated().sum()

    if dupe_check:
        print(f"ERROR {dupe_check} duplicate ID + ON combinations detected.")
        sys.exit(1)

    if val_handling == "all" and len(values) > 1:
        # one wide table per value, stacked with a value_type column
        wide_dfs = []
        for val in values:
            wide_df, value_name = widenChunk(long_df, id_col, on_col, values,
                                             val_handling, lbls, all_val=val)
            wide_dfs.append(wide_df)
        wide_df = pl.concat(wide_dfs, how="vertical")
    else:
        wide_df, value_name = widenChunk(long_df, id_col, on_col, values,
                                         val_handling, lbls)

    return wide_df, value_name


def runWiden(args, write_file: bool = True) -> tuple[Path | None, pl.DataFrame | None]:
    # write_file only matters in memory, the stream path always writes
    stime = time.perf_counter()
    dt = date.today().strftime("%Y%m%d")

    data_path = args.input

    ID_COL = args.id_col
    ON_COL = args.on_col
    values = args.values if isinstance(args.values, list) else [args.values]
    LABELS = args.labels # list of different sample labels
    cols = [ID_COL, ON_COL, *LABELS, *values]

    print("[widen] Reading data...")

    # temp name, renamed once the value name is known
    tmp_path = args.out_dir / f"widen_data_{dt}.tmp.tsv.gz"

    # stays None on stream
    wide_df = None

    if args.stream:
        # chunked path: full table is never held in memory
        lazy_long = readData(data_path, cols, args.filter_chr, ON_COL, lazy=True)
        wide_shape, values = widenStream(lazy_df=lazy_long,
                                            id_col=ID_COL,
                                            on_col=ON_COL,
                                            values=values,
                                            val_handling=args.val_handling,
                                            lbls=LABELS,
                                            chunk_size=args.chunk_size,
                                            tmp_path=tmp_path)
    else:
        # in-memory path: whole table is kept in memory
        long_df = readData(data_path, cols, args.filter_chr, ON_COL,lazy=False)
        wide_df, values = widenMemory(long_df=long_df,
                                        id_col=ID_COL,
                                        on_col=ON_COL,
                                        values=values,
                                        val_handling=args.val_handling,
                                        lbls=LABELS)
        wide_shape = wide_df.shape

        # same gzipped tsv the stream path writes
        if write_file:
            with gzip.open(tmp_path, "wb", compresslevel=6) as gz_file:
                wide_df.write_csv(gz_file, separator="\t")

    # no file exists to name or rename when nothing was written
    out_path = None
    if args.stream or write_file:
        print("[widen] Outputting widened df...")
        if args.filter_chr:
            out_path = args.out_dir / f"{ID_COL.replace("_", "")}_{ON_COL.replace("_", "").replace(" ", "")}_{values.replace("_", "").replace(" ", "")}_{"-".join(args.filter_chr)}_{dt}.tsv.gz"
        else:
            out_path = args.out_dir / f"{ID_COL.replace("_", "")}_{ON_COL.replace("_", "").replace(" ", "")}_{values.replace("_", "").replace(" ", "")}_{dt}.tsv.gz"

        # already written chunk by chunk, just rename
        tmp_path.replace(out_path)


    etime = time.perf_counter()
    rtime = etime - stime

    print("---Widen Complete---")
    print(f"Runtime                     : {rtime:.3}s")
    print(f"Post pivot & nans drop shape: {wide_shape}")
    if out_path:
        print(f"Output file to              : {out_path}")


    return out_path, wide_df