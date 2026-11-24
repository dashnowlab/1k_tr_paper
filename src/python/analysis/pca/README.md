# pca_from_long
 
Long-form table -> wide table -> PCA plots.
 
## Layout
    cli.py          entry point, argument parsing
    widen_data.py   long -> wide (in memory or chunked)
    pca.py          scale, PCA, scree/PCA plots, optional clustering
 
## Usage
    python -m pca_from_long.cli <widen|pca|run> [options]
 
    widen : long .tsv/.parquet -> wide .tsv.gz
    pca   : wide .tsv.gz -> plots
    run   : widen, then pca
 
    python -m pca_from_long.cli run --input long.tsv --out_dir out \
        --id_col sample --on_col pos --vals v1 v2 --lbls cont pop --extra_lbl run1

## 1kgp Usage
    python -m pca run --input sampled_parwuet --out_dir out_dir \
        --id_col sample --on_col pos --vals v1 v2 --lbls cont pop --extra_lbl run1
 
## Common flags
    --val_handling   max | min | sum | all (multiple --vals)
    --stream         chunked widen for low memory; pca reads the file
    --keep_file      run only: keep the widened .tsv.gz (default: discard)
    --impute         pca: mean-impute NaNs instead of dropping columns
    --pcs X Y        pca: PCs to plot (default 1 2)
    --combine_pop SUPER POP   pca: shade POP colors by SUPER
 
Note: input must contain a `sample` column (hardcoded in `readData`).
