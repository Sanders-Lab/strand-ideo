import polars as pl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import sys
from pathlib import Path
from tqdm import tqdm


class StrandIdeogram():
    def __init__(self,
                 ideo_dt,
                 median_reads_line=False,
                 out_file=None,
                 figsize=(20, 12),
                 ):
        self.ideo_dt = ideo_dt
        if out_file is None:
            sys.exit("out_file cannot be None, please supply it suitably!")
        else:
            self.out_file = Path(out_file)
        self.chrom_order = ["chr" + str(x) for x in range(1, 23)]
        self.chrom_order.extend(["chrX", "chrY"])
        self.strand_colours = {
                "c": "#668b8b",
                "w": "sandybrown"}
        self.figsize = figsize
        self.median_reads_line = median_reads_line

    def _proc_ideo_dt(self):
        self.ideo_dt = (self.ideo_dt
                        .with_columns(pl.col("chrom")
                                      .cast(pl.Enum(self.chrom_order)),
                                      "start", "end", "cell",
                                      (pl.col("w") * -1)
                                      .alias("w"),
                                      "c",
                                      (pl.col("w").abs() + pl.col("c"))
                                      .median()
                                      .over("cell")
                                      .alias("med_count"),
                                      )
                        .sort("chrom", "start", "end", "cell")
                        .with_columns(pl.int_range(end=pl.len())
                                      .over("cell", "chrom")
                                      .alias("bin"))
                        )

        if "annot" not in self.ideo_dt.columns:
            self.ideo_dt = (self.ideo_dt
                            .with_columns(pl.concat_str(
                                ("sample", "cell"),
                                separator=": "
                                ))
                            )

        self.max_bin = self.ideo_dt["bin"].max()

        print("StrandIdeogram: ideo_dt processed...")
        return self

    def _plot_ideogram(self):
        print("StrandIdeogram: plotting cells to file...")
        with PdfPages(self.out_file) as f:
            for cell, dt1 in tqdm(self.ideo_dt.group_by("cell", maintain_order=True), total=self.ideo_dt.n_unique("cell")):
                fig, axs = plt.subplots(figsize=self.figsize,
                                        ncols=self.ideo_dt.n_unique("chrom"),
                                        sharey=True,
                                        sharex=True,
                                        layout="constrained")

                for chrom, dt2 in dt1.group_by("chrom"):
                    it = dt2["chrom"].to_physical().first()
                    ax = axs[it]
                    ax.fill_betweenx(data=dt2,
                                     y="bin",
                                     x1="c",
                                     x2=0,
                                     step="mid",
                                     color=self.strand_colours["c"],
                                     rasterized=True
                                     )
                    ax.fill_betweenx(data=dt2,
                                     y="bin",
                                     x1="w",
                                     x2=0,
                                     step="mid",
                                     color=self.strand_colours["w"],
                                     rasterized=True
                                     )

                    ax.vlines(x=0,
                              ymin=0,
                              ymax=dt2["bin"].max(),
                              linewidth=1.,
                              color="black",
                              linestyle="-")

                    if self.median_reads_line:
                        ax.vlines(x=dt2["med_count"].first(),
                                  ymin=0,
                                  ymax=dt2["bin"].max(),
                                  linewidth=0.7,
                                  colors="dimgray",
                                  linestyle=":")
                        ax.vlines(x=-dt2["med_count"].first(),
                                  ymin=0,
                                  ymax=dt2["bin"].max(),
                                  linewidth=0.7,
                                  colors="dimgray",
                                  linestyle=":")

                    yticks = list(range(0, 1201, 100))
                    ax.set_yticks(yticks)
                    ax.set_yticklabels([str(int(x * .2)) for x in yticks])
                    ax.set_xticks([])
                    ax.set_xlabel("")
                    ax.set_ylabel("")
                    ax.set_xlim(xmax=dt2["med_count"].first() * 2,
                                xmin=dt2["med_count"].first() * -2)
                    ax.set_xlabel(chrom[0].removeprefix("chr"))

                    if it > 0:
                        ax.tick_params(axis="y",
                                       which="both",
                                       left=False)

                    # managing spines to make the plot clean
                    if it == 0:
                        ax.spines["left"].set_linewidth(1.)
                        ax.spines["left"].set_color("black")
                        ax.spines["right"].set_linewidth(0.)
                        ax.spines["top"].set_linewidth(0.)
                    elif it == self.ideo_dt["chrom"].n_unique() - 1:
                        ax.spines["right"].set_linewidth(1.)
                        ax.spines["right"].set_color("black")
                        ax.spines["left"].set_linewidth(0.)
                        ax.spines["top"].set_linewidth(0.)
                    else:
                        for spine in ["left", "right", "top"]:
                            ax.spines[spine].set_linewidth(0.)

                    ax.spines["bottom"].set_linewidth(1.)
                    ax.spines["bottom"].set_color("black")

                fig.suptitle(dt2["annot"].first())
                fig.supxlabel("Watson | Crick")
                fig.supylabel("Genomic coordinates (Mb)")

                f.savefig(fig)
                plt.close(fig)


    def plot(self):
        self._proc_ideo_dt()._plot_ideogram()
