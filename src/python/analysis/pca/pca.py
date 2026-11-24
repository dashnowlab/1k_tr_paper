from datetime import date
import time
from pathlib import Path
import sys

import numpy as np
import polars as pl
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans


def buildCombPallete(scl_df: pl.DataFrame, 
                           super_col: str, pop_col: str) -> dict:
    # one base color per superpopulation
    base_colors = sns.color_palette(n_colors=scl_df[super_col].n_unique())

    # unique super - pop pairs, sorted so colors line up with seaborn's sorted hue order
    pairs = scl_df.select([super_col, 
                           pop_col]).unique().sort([super_col, pop_col])

    palette = {}
    for base_color, group in zip(base_colors,
                pairs.partition_by(super_col, maintain_order=True)):
        pops = group[pop_col].to_list()
        shades = sns.light_palette(base_color, n_colors=len(pops) + 2)[2:]
        palette.update(zip(pops, shades))

    return palette


def PCACluster(pca_df: pl.DataFrame, scl_df: pl.DataFrame, 
               id_col: str, out_path: str | Path, k = 2):
    km = KMeans(n_clusters=k, random_state=42)
    cl = km.fit_predict(pca_df)

    scl_df.with_columns(
        pl.Series("cluster", cl)
    ).select([id_col, "cluster"]).write_csv(out_path, separator="\t", compression="gzip")


def imputeCols(wdf: pl.DataFrame, val_cols: list) -> tuple[pl.DataFrame, list]:
    # impute NaNs with mean of corresponding column
        # keep only columns that have at least one non-null value
    val_cols = [col for col in val_cols if wdf[col].null_count() < wdf.height]

    # cast all val cols to Float64 first
    wdf = wdf.with_columns([
        pl.col(col).cast(pl.Float64) for col in val_cols
    ])

    # separate fully null columns from partially null
    val_cols = [col for col in val_cols if not wdf[col].is_nan().all() and wdf[col].drop_nulls().len() > 0]

    # impute remaining
    wdf = wdf.with_columns([
        pl.col(col)
        .fill_nan(None)
        .fill_null(pl.col(col).fill_nan(None).mean())
        for col in val_cols
    ])

    return wdf, val_cols


def plotPCA(pca_df: pl.DataFrame, scl_df: pl.DataFrame, 
            loi: str, out_path: str | Path, title="", 
            pc_x=1, pc_y=2, palette=None):
    fig, ax = plt.subplots()

    sns.scatterplot(pca_df,
                     x=f"PC{pc_x}", 
                    y=f"PC{pc_y}",
                    hue=scl_df[loi],
                    hue_order=list(palette) if palette else None,  # groups legend by continent
                    style=scl_df["value_type"] if "value_type" \
                        in scl_df.columns else None,
                    alpha=0.7,
                    palette=palette,
                    #palette='viridis',
                    #legend=False,
                    ax=ax)

    # move legend outside the plot frame, to the right
    sns.move_legend(ax, "upper left", bbox_to_anchor=(1.02, 1))

    # norm = plt.Normalize(pca_df['PC3'].min(), pca_df['PC3'].max())
    # sm = plt.cm.ScalarMappable(cmap='viridis', norm=norm)
    # sm.set_array([])
    # fig.colorbar(sm, ax=ax, label='AT_all1_len')
    plt.title(title)
    plt.savefig(out_path, bbox_inches="tight") 


def plotScree(pca_object: PCA, out_path: str | Path, num_components = 20):
     # clamp to the actual number of components available
    num_components = min(num_components, 
                         len(pca_object.explained_variance_ratio_))

    components = np.arange(1, num_components + 1)

    sns.barplot(y = pca_object.explained_variance_ratio_[0: num_components],
                x = components,
                )
    sns.lineplot(y = pca_object.explained_variance_ratio_[0: num_components],
                x = components - 1, # have to shift, because lineplot treats the x as numerical indices, unlike barplot
                marker='o', 
                linestyle='-',
                color='black', 
                linewidth=2
                )

    plt.xlabel("principal  Component")
    plt.ylabel("Explained variance ratio")
    plt.title(f"Top {num_components} Principal Components")
    plt.savefig(out_path)


def prepData(wdf: pl.DataFrame, id_col: str, 
              lbls: list, impute: bool = False) -> tuple[pl.DataFrame, list]:

    
    # exclude value_type from scaling if present
    extra_meta = ["value_type"] if "value_type" in wdf.columns else []

    # get list of columns that are not ID or label cols
    val_cols = [col for col in wdf.columns 
                if col != id_col 
                and col not in lbls 
                and col not in extra_meta]

    # print(wdf.select(val_cols).null_count())  # polars nulls
    # print(wdf.select(val_cols).select(pl.all().is_nan().sum()))  # float NaNs

    if impute:
        wdf, val_cols = imputeCols(wdf, val_cols)
    else:
        # cast first so is_nan works on every column
        wdf = wdf.with_columns([
            pl.col(col).cast(pl.Float64) for col in val_cols
        ])

        # default: drop columns with any null or NaN
        val_cols = [col for col in val_cols
                    if wdf[col].null_count() == 0
                    and wdf[col].is_nan().sum() == 0]

    # setup scaler
    sc = StandardScaler().set_output(transform="polars")

    # create dataframe of scaled values
    scaled_df = sc.fit_transform(wdf.select(val_cols))

    # combine the id column with the scaled dataframe
    scl_df = pl.concat(
        [wdf.select([id_col, *lbls, *extra_meta]), scaled_df],
        how="horizontal"
    )

    # only label GM/HG when the ids look like sample ids
    # if scl_df[id_col].str.contains("GM|HG").any():
    #     scl_df = scl_df.with_columns(
    #         pl.when(pl.col(id_col).str.contains("GM"))
    #         .then(pl.lit("GM"))
    #         .otherwise(pl.lit("HG"))
    #         .alias("sample_type")
    #     )

    # change null vals in labels to "NONE" for plotting purposes
    scl_df = scl_df.with_columns(
        pl.col(lbls).fill_null("NONE")
    )

    return scl_df, val_cols


def calcPCA(scl_df, val_cols) -> tuple[pl.DataFrame, PCA]:
    pca = PCA(n_components=0.95)
    pca_df = pl.DataFrame(pca.fit_transform(scl_df[val_cols]))
    #print(pca.explained_variance_ratio_)

    new_cols = []
    for i, col in enumerate(pca_df.columns):
        new_cols.append(f"PC{i + 1}")

    pca_df.columns = new_cols

    return pca_df, pca


def runPCA(args, wide_df: pl.DataFrame | None = None):
    stime = time.perf_counter()
    dt = date.today().strftime("%Y%m%d")
    sns.set_style("whitegrid")  # seaborn plot settings

    out_path = args.out_dir
    data_path = args.input
    ID_COL = args.id_col
    ON_COL = args.on_col
    VALUES = "_".join(args.values) # vals is a list, filenames need a string
    LABELS = args.labels # list of different sample labels
    pc_x, pc_y = tuple(args.pcs)
    combine_pop = tuple(args.combine_pop) if args.combine_pop else None

    # output path for PCA figs
    scree_out = out_path / f"Scree_{VALUES}_{dt}"

    # read widened data to dataframe
    print("[pca]  Reading data...")
    # skip the read when widen passed the dataframe in memory
    if wide_df is None:
        wide_df = pl.read_csv(data_path, separator="\t")

    print("[pca]  Prepping data...")
    scl_df, val_cols = prepData(wide_df, ID_COL, LABELS, args.impute)

    print("[pca]  Running PCA...")
    pca_df, pca_obj = calcPCA(scl_df, val_cols)

    print("[pca]  Plotting PCA data...")
    plotScree(pca_obj, scree_out)

    # combine_pop: pop plot is shaded by super color, so super plot is redundant
    super_col, pop_col = combine_pop if combine_pop else (None, None)
    plot_labels = LABELS
    if combine_pop:
        plot_labels = [lbl for lbl in LABELS if lbl != super_col]
        combined_palette = \
            buildCombPallete(scl_df, super_col, pop_col)

    # plot pca with every label
    for lbl in plot_labels:
        pca_out = out_path / f"PCA_{VALUES}_over_{ON_COL}_with_{lbl.replace(" ", "")}_{args.extra_lbl}_{dt}"
        plotPCA(pca_df, 
                scl_df, 
                lbl, 
                pca_out,
                f"PCA by {VALUES}",
                pc_x=pc_x,
                pc_y=pc_y,
                palette=combined_palette if \
                    lbl == pop_col and combine_pop else None)

        # if passed, run cluster analysis
        if args.run_clust:
            clust_out = out_path.parent / "data" / \
                f"PCA_Cluster_Results_{VALUES}_over_{ON_COL}_with_{lbl.replace(" ", "")}_{args.extra_lbl}_{dt}"
            PCACluster(pca_df, scl_df, ID_COL, clust_out)


    etime = time.perf_counter()
    rtime = etime - stime

    # put final output to console as well
    print("---PCA Complete---")
    print(f"Runtime : {rtime:.3}s")
    print(f"Output plots  : {pca_out.parent}")
    