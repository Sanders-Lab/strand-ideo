import argparse
from src import strand_ideo
import polars as pl
import seaborn as sns

################################################################################
# Constants
################################################################################
sns.set_theme(style="ticks", font_scale=2., palette="pastel")

################################################################################
# Parsing command line args
################################################################################
parser = argparse.ArgumentParser(prog="Strand-Ideo",
                                 description="Make ideograms with Strand-seq binned data.")

parser.add_argument("--counts_dt",
                    required=True,
                    type=str,
                    help="counts file to plot to ideogram")
parser.add_argument("--out_file",
                    required=True,
                    type=str,
                    help="ideogram file for output")
parser.add_argument("--median_reads_line",
                    type=bool,
                    default=False,
                    help="Boolean to plot median reads of the cell line on chromosomes.")
parser.add_argument("--figsize_w",
                    type=int,
                    default=20,
                    help="Width of the figure, in inches")
parser.add_argument("--figsize_h",
                    type=int,
                    default=12,
                    help="Height of the figure, in inches")

args = parser.parse_args()


################################################################################
# plotting
################################################################################
ideo_dt = (pl.scan_csv(args.counts_dt,
                       schema_overrides=dict(c=pl.Float64,
                                             w=pl.Float64),
                       separator="\t")
           .with_columns(pl.concat_str((pl.col("sample"), pl.col("cell")),
                                       separator=": "
                                       )
                         .alias("annot"))
           .collect()
           )
print(ideo_dt)
print(f"StrandIdeogram: read ideo_dt file...")

sig = strand_ideo.StrandIdeogram(ideo_dt=ideo_dt,
                                 median_reads_line=args.median_reads_line,
                                 out_file=args.out_file,
                                 figsize=(args.figsize_w, args.figsize_h))
sig.plot()

print(f"StrandIdeogram: plotted ideogram to {args.out_file}!")
