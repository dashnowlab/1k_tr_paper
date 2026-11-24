import argparse
import sys
from pathlib import Path

from .widen_data import runWiden
from .pca import runPCA

"""
Description: command line entry point
    run   : widen -> pca
    widen : widen only
    pca   : pca only
"""

def makeDirs(*dirs: Path):
    # output dirs must exist before the log files are opened
    for directory in dirs:
        directory.mkdir(parents=True, exist_ok=True)


def addWidenArgs(parser: argparse.ArgumentParser):
    # moved from 01_widen_data.py
    parser.add_argument("--input", type=Path)
    parser.add_argument("--out_dir", type=Path)
    parser.add_argument("--id_col", type=str)
    parser.add_argument("--on_col", type=str)
    parser.add_argument("--values",
                type=str,
                nargs="+",     # accepts one or more values
                help="one or more value columns")
    parser.add_argument("--val_handling", 
                        type=str, 
                        nargs='?', # 0 or 1
                        default="max",
                        help="Method for handling multiple vals")
    parser.add_argument("--labels",
                        type=str,
                        nargs="*",  # 0 or more
                        default=[],
                        help="Label columns")
    parser.add_argument("--filter_chr",
                        type=str,
                        nargs="*",     
                        default=[],
                        help="Chromosomes to filter e.g. chr1 chr2 chrX")
    parser.add_argument("--chunk_size",
                        type=int,
                        default=20,
                        help="Ids per chunk")
    parser.add_argument("--stream",
                        action="store_true",
                        default=False,
                        help="Widen in chunks and pass pca the file path instead of the dataframe")


def addPCAArgs(parser: argparse.ArgumentParser):
    # moved from 02_pca.py
    parser.add_argument("--input", type=Path)
    parser.add_argument("--out_dir", type=Path)
    parser.add_argument("--extra_lbl", type=str)
    parser.add_argument("--id_col", type=str)
    parser.add_argument("--on_col", type=str)
    parser.add_argument("--values",
                type=str,
                nargs="+",     # accepts one or more values
                help="one or more value columns")
    parser.add_argument("--labels",
                        type=str,
                        nargs="*",
                        default=[],
                        help="Label columns")
    parser.add_argument("--run_clust", 
                        action="store_true", 
                        default=False,
                        help="Flag for post-pca cluster analysis")
    parser.add_argument("--pcs",
                        type=int,
                        nargs=2,
                        default=[1, 2],
                        metavar=("PC_X", "PC_Y"),
                        help="PC numbers to plot e.g. --pcs 1 3")
    parser.add_argument("--impute",
                    action="store_true",
                    default=False,
                    help="Impute null/NaN with column mean instead of dropping columns")
    parser.add_argument("--combine_pop",
                    type=str,
                    nargs=2,
                    default=None,
                    metavar=("SUPER_COL", "POP_COL"),
                    help="Color POP_COL by shades of its SUPER_COL color e.g. --combine_pop continent country")


def parseArgs() -> argparse.Namespace:
    parser = argparse.ArgumentParser(prog="pca_from_long")
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run",
                                       help="widen then pca",
                                       conflict_handler="resolve")
    addWidenArgs(run_parser)
    addPCAArgs(run_parser)
    # run only: widen alone always writes, pca alone has no widened file
    run_parser.add_argument("--keep_file",
                            action="store_true",
                            default=False,
                            help="Keep the widened tsv.gz after run instead of discarding it")

    widen_parser = subparsers.add_parser("widen", help="long form -> wide table")
    addWidenArgs(widen_parser)

    pca_parser = subparsers.add_parser("pca", help="wide table -> PCA plots")
    addPCAArgs(pca_parser)

    return parser.parse_args()


def main():
    args = parseArgs()

    # stays None unless widen keeps the table in memory
    wide_df = None

    if args.command == "widen" or args.command == "run":
        makeDirs(args.out_dir)

        # widen alone always writes, run only writes when asked to keep it
        write_file = args.command == "widen" or args.keep_file
        widen_out, wide_df = runWiden(args, write_file)

        # pca reads the widened file when no dataframe was kept
        if args.command == "run" and wide_df is None:
            args.input = widen_out

    if args.command == "pca" or args.command == "run":
        makeDirs(args.out_dir)
        runPCA(args, wide_df)

    # stream always writes the file for pca, so discard it unless kept
    # only reached if pca succeeds 
    if args.command == "run" and args.stream and not args.keep_file:
        widen_out.unlink()
        print(f"[run] Removed temp widened file: {widen_out}")


if __name__ == "__main__":
    main()