#!/usr/bin/env python3
import logging
from typing import NamedTuple
# flair is imported before numpy, since it sets OPENBLAS_NUM_THREADS
from flair.cli_help import FlairHelpFormatter
from flair.cli_retired import RetiredCheckParser
from flair.flair_bed import FlairBedReader
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patches as mplpatches  # noqa: E402
from flair import FlairInputDataError  # noqa: E402
from flair.pycbio.sys import cli, fileOps, loggingOps  # noqa: E402
from flair.counts_matrix_tsv import read_sample_columns, read_counts_rows  # noqa: E402
from flair.run_checks import check_input_files, check_option_ranges  # noqa: E402
from flair.run_logging import configure_logging  # noqa: E402

def build_parser():
    desc = '''Produces two images, one of the isoform models and another of the usage proportions.
    The isoforms plotted are the most highly expressed across all the samples; the minor ones
    are aggregated into a gray bar.  --min_reads and --palette plot more of them.'''
    parser = RetiredCheckParser(prog='plot_isoform_usage', formatter_class=FlairHelpFormatter, description=desc)
    parser.add_argument('isoforms', type=str, action='store',
                        help='isoforms in BED format')
    parser.add_argument('counts_matrix', type=str, action='store',
                        help='isoform counts')
    parser.add_argument('gene_name', type=str, action='store',
                        help='the gene to plot, as the gene_id column of the counts matrix names '
                             'it. The isoform BED is searched by isoform name, not by gene, so it '
                             'need not name the gene at all')
    parser.add_argument('-o', '--output', type=str,
                        help='prefix used for output files (default: the gene name)')
    parser.add_argument('--min_reads', type=int, default=6,
                        help='an isoform is plotted on its own when some sample has at least this '
                             'many of its reads; one below it in every sample goes into the gray '
                             'minor-isoform bar (default: %(default)s)')
    parser.add_argument('--palette',
                        help='a palette file, to plot more than 7 isoforms at once or to change the '
                             'colors used: a line of one hex color for each isoform')
    loggingOps.addCmdOptions(parser, defaultLevel=logging.INFO)
    return parser


hex_colors = ['#ba748a', '#3498db', "#34495e"]
name_colors = ['xkcd:windows blue', 'xkcd:faded green', 'xkcd:dusty purple', 'xkcd:amber']
gray = "xkcd:greyish"


class PlotIsoform(NamedTuple):
    """one isoform to draw: its exon sizes and starts, its plot colour, its
    productivity and its name.  starts are relative to the plot's lower bound"""
    sizes: list
    starts: list
    color: str
    productivity: str
    name: str


def parse_bed(bedfile, keepiso, *, names=False):
    """keepiso maps an isoform name to its plot colour, and is what selects the
    isoforms to draw.  It had a default of set(), the wrong type for the lookup
    below, so calling this without it raised TypeError rather than doing nothing."""
    info = []
    usednames = []
    lowbound, upbound = 1e9, 0
    gene_strand = None
    for bed in FlairBedReader(bedfile):
        if bed.name in keepiso:
            blocksizes = [x.end - x.start for x in bed.blocks]
            blockstarts = [x.start for x in bed.blocks]
            gene_strand = bed.strand
            lowbound = min(lowbound, bed.chromStart)
            upbound = max(upbound, bed.chromEnd)
            info += [PlotIsoform(blocksizes, blockstarts, keepiso[bed.name], bed.productivity, bed.name)]
            usednames += [bed.name]
    upbound += 100  # padding up and downstream of isoforms
    lowbound -= 100
    for i in range(len(info)):
        info[i] = info[i]._replace(starts=[n - lowbound for n in info[i].starts])

    if len(info) == 0:
        raise FlairInputDataError(
            f"{bedfile}: none of the isoforms to plot are in it; name a gene the BED has, "
            "and give the BED and the counts matrix of one flair run")
    if names:
        return info, usednames
    else:
        return info, lowbound, upbound, gene_strand, usednames


def _isoform_end(iso):
    "the end of the isoform's rightmost block, which need not be the last of its blocks"
    last = max(iso.starts)
    return last + iso.sizes[iso.starts.index(last)]


def pack(data, rev=True, tosort=True):
    starts = [max(d.starts) for d in data] if rev else [min(d.starts) for d in data]  # sort by right or left end
    if tosort:
        data = [d for (s, d) in sorted(zip(starts, data))]
    else:
        data = [d for s, d in zip(starts, data)]
    packed = [[data[0]]]
    ends = [_isoform_end(data[0])]
    for i in range(1, len(data)):
        min_start = min(data[i].starts)
        end = _isoform_end(data[i])
        pos = -1
        for j in range(len(packed)):
            if ends[j] + 5 < min_start:  # added the plus 5 for spacing between reads
                pos = j  # pack this read with the read at position j
                break
        if pos >= 0:
            packed[pos] += [data[i]]
            # the furthest end on the row, not this isoform's: with tosort=False the
            # data is in no positional order, so a short isoform packed after a long
            # one lowered the row's end and the next isoform tested against it was
            # drawn on top of the long one
            ends[pos] = max(ends[pos], end)
        else:
            packed += [[data[i]]]
            ends += [end]
    return packed


# edgewidth on all blocks
BLOCK_EDGE_WIDTH = 1.5


def _isoform_label(iso, upper, lower, strand):
    "where the isoform's name goes, and whether it is right aligned there"
    iso_start, iso_end = iso.starts[0], iso.starts[-1] + iso.sizes[-1]
    if strand == '+':
        right_aligned = iso_start / (upper - lower) > 0.81
        return (iso_end if right_aligned else iso_start), right_aligned
    right_aligned = iso_end / (upper - lower) < 0.19
    return (iso_start if right_aligned else iso_end), right_aligned


def _block_patches(productivity, corner, size, height, color):
    "the rectangles of one exon block: filled when productive, hatched for a PTC, else outlined"
    ew = BLOCK_EDGE_WIDTH
    if productivity == 'PRO':
        return [mplpatches.Rectangle(corner, size, height, facecolor=color, linewidth=ew,
                                     edgecolor=color, zorder=10)]
    if productivity == 'PTC':
        outline = mplpatches.Rectangle(corner, size, height, facecolor='none', edgecolor=color,
                                       linewidth=ew, zorder=10, hatch='////')
    else:
        outline = mplpatches.Rectangle(corner, size, height, facecolor='none', edgecolor=color,
                                       linewidth=ew, zorder=10, alpha=1)
    return [outline, mplpatches.Rectangle(corner, size, height, facecolor=color, linewidth=0,
                                          zorder=10, alpha=0.2)]


def _plot_isoform_blocks(panel, iso, y, height, l):
    "one isoform's exon blocks, with the lines joining them"
    for k in range(len(iso.sizes)):
        for rectangle in _block_patches(iso.productivity, [iso.starts[k], y - height / 2],
                                        iso.sizes[k], height, iso.color):
            panel.add_patch(rectangle)
        if k > 0:
            panel.plot([iso.starts[k - 1] + iso.sizes[k - 1], iso.starts[k]], [y] * 2, 'k-', lw=l)


def _plot_isoform(panel, iso, y, upper, lower, strand, height, l):
    "one isoform on its row: its name, then its blocks"
    x, right_aligned = _isoform_label(iso, upper, lower, strand)
    panel.text(x, y - height / 2 + 1, iso.name, fontsize=8,
               ha='right' if right_aligned else 'left', va='center')
    _plot_isoform_blocks(panel, iso, y, height, l)


def plot_blocks(data, panel, upper, lower, strand, height=.5, l=0.8):
    "the packed rows of PlotIsoforms, two units apart up the panel"
    panel.set_xlim(1, upper - lower + 2)
    if strand == '-':  # flip axes so that the isoforms are plotted 5' -> 3'
        panel.set_xlim(upper - lower + 2, 1)
    panel.set_ylim(-.6, len(data) * 2 - .4)

    panel.tick_params(axis='both', which='both',
                      bottom=False, labelbottom=False,
                      left=False, labelleft=False,
                      right=False, labelright=False,
                      top=False, labeltop=False)

    for row, isoforms in enumerate(data):
        for iso in isoforms:
            _plot_isoform(panel, iso, row * 2, upper, lower, strand, height, l)


# a proportions row is [name] + one count per sample + [total]; a row to plot has
# its colour appended, which puts its total second from the end
PROPORTIONS_ROW_TOTAL = -1
PLOT_ROW_TOTAL = -2


def _add_counts_row(row, gray_bar, totals, proportions, sample_ids, min_reads):
    """One counts-matrix row: an isoform below min_reads in every sample goes into the
    gray minor-isoform bar, the rest get their own bar."""
    counts = [float(x) for x in row.counts]
    if all(x < min_reads for x in counts):
        for i in range(len(sample_ids)):
            gray_bar[0][i + 1] += counts[i]   # add to gray bar bc expression is too low
            totals[i] += counts[i]
        gray_bar[0][PLOT_ROW_TOTAL] += sum(counts)
    else:
        # a kept isoform's counts reach totals in the colour loop below
        proportions += [[row.isoform_id] + counts + [sum(counts)]]


def read_color_palette(palette_file):
    """One color per line.  At least six are needed, since four of them also serve as
    the base colors."""
    colors = [line.strip() for line in fileOps.iterLines(palette_file) if line.strip() != '']
    if len(colors) < 6:
        raise FlairInputDataError(
            f"{palette_file}: found {len(colors)} colors, at least 6 are needed; "
            "the file contains one color per line")
    return colors


def _gene_proportions(args, sample_ids, gray_bar):
    """the counts of each isoform of the gene, with those below --min_reads in every
    sample in the gray bar, and the totals of the gray bar's samples"""
    proportions = []
    totals = [0] * len(sample_ids)
    for row in read_counts_rows(args.counts_matrix):
        if row.gene_id == args.gene_name:
            _add_counts_row(row, gray_bar, totals, proportions, sample_ids, args.min_reads)
    return proportions, totals


def _color_proportions(proportions, gray_bar, totals, sample_ids, color_palette):
    """the isoforms in expression order, each with a color and counted into the
    totals; those past the end of the palette go into the gray bar.  Returns the rows
    to plot and the isoform -> color of the ones plotted separately"""
    keepiso = {}  # isoforms that they have a sufficient proportion of reads mapping to them
    colored = []
    for p in sorted(proportions, key=lambda x: x[PROPORTIONS_ROW_TOTAL], reverse=True):  # by expression
        counts = p[1:-1]
        for i in range(len(sample_ids)):
            totals[i] += counts[i]
        if len(colored) == len(color_palette):  # the colors ran out: into the gray bar
            for i in range(len(sample_ids)):
                gray_bar[0][i + 1] += counts[i]
            gray_bar[0][PLOT_ROW_TOTAL] += p[PROPORTIONS_ROW_TOTAL]
        else:
            keepiso[p[0]] = color_palette[len(colored)]
            colored.append(p + [color_palette[len(colored)]])
    return [gray_bar[0]] + colored, keepiso


def _usage_panel(sample_ids):
    "the figure and axes of the usage proportions, one bar a sample"
    figwidth = 1 + len(sample_ids) * 7 / 10
    fig = plt.figure(figsize=(figwidth, 6))  # proportion usage figure
    figstart = 0.7 / figwidth
    panel = fig.add_axes([figstart, 0.11, 1 - figstart - 0.02, 0.88], frameon=False)  # plotting the proportion of expression
    panel.tick_params(axis='both', which='both',
                      bottom=True, labelbottom=True,
                      left=True, labelleft=True,
                      right=False, labelright=False,
                      top=False, labeltop=False, labelsize=8)
    return fig, panel


def _bar_labels(panel, sample, height, percentage, reads):
    "the usage percentage and the read count of one isoform's bar, where they fit in it"
    if percentage >= 7.5:  # add usage percentage
        panel.text(sample + 1 + .07, height + percentage / 2, str(round(percentage, 1)) + '%',
                   fontsize=10, ha='center', va='center', color='white')
    if percentage >= 12.25:  # add read num
        what = ' read' if reads == 1 else ' reads'
        panel.text(sample + 1 + (.45 if reads == 1 else .44), height + 1.75, str(int(reads)) + what,
                   fontsize=6, ha='right', va='center', color='white')


def _draw_usage_bars(panel, proportions, totals, sample_ids):
    """a stacked bar of each sample's isoform usage, the most used isoform at the
    bottom.  By each row's total over the samples, the column before its colour: by
    the first sample's count alone, every sample's bar was stacked in sample 1's
    order and the rest were not in usage order"""
    heights = [0] * len(sample_ids)
    for iso in sorted(proportions, key=lambda x: x[PLOT_ROW_TOTAL], reverse=True):
        for i in range(len(sample_ids)):
            # a sample with no reads of the gene has no bar
            if totals[i] > 0:
                percentage = iso[1 + i] / totals[i] * 100
                panel.add_patch(mplpatches.Rectangle([i + 1 - 0.4, heights[i]],
                                                     width=0.9, height=percentage, facecolor=iso[-1], linewidth=0))
                _bar_labels(panel, i, heights[i], percentage, iso[1 + i])
                heights[i] += percentage


def _draw_usage_axes(panel, sample_ids):
    "the guide lines every 20 percent, the sample names and the axis bounds"
    xlim = len(sample_ids) + 0.5  # guide lines every 20%
    for percent in (0, 20, 40, 60, 80, 100):
        panel.plot([-1, xlim], [percent, percent], 'r--', lw=.75, alpha=.3, zorder=0)
    panel.set_xticks(np.arange(1, xlim))
    panel.set_xticklabels(sample_ids, rotation=20, ha='right')
    panel.set_xlim(0.5, xlim)
    panel.set_ylim(0, 100)
    panel.set_ylabel('Percent Usage', fontsize=12)


def _plot_isoform_structures(args, keepiso):
    "the figure of each isoform's exon structure"
    fig = plt.figure()
    panel = fig.add_axes([0.005, 0.015, .99, 0.97], frameon=True)  # annotation
    isoforms, lower, upper, strand, names = parse_bed(args.isoforms, keepiso)
    # productivity is empty in a BED whose productivity column was never filled in
    isoforms = sorted(isoforms, key=lambda iso: iso.productivity or '', reverse=True)
    packed = pack(isoforms, rev=False, tosort=False)
    plot_blocks(packed, panel, upper, lower, strand, l=1)
    return fig


def _save_figure(fig, pdf_path):
    "write atomically; the path appears only once complete"
    with fileOps.AtomicFileCreate(pdf_path) as tmp_pdf:
        fig.savefig(tmp_pdf, transparent=True)


def plot_isoform_usage(args):
    # the gene is always in the name, since one prefix may be used for several genes
    prefix = f'{args.output}_{args.gene_name}' if args.output else args.gene_name
    color_palette = read_color_palette(args.palette) if args.palette else name_colors + hex_colors

    sample_ids = read_sample_columns(args.counts_matrix)
    # the gray minor-isoform bar, with the columns of a coloured row, its total
    # before its colour, so every row of the plot is indexed alike
    gray_bar = [['lowexpr'] + [0] * len(sample_ids) + [0, gray]]
    proportions, totals = _gene_proportions(args, sample_ids, gray_bar)
    proportions, keepiso = _color_proportions(proportions, gray_bar, totals, sample_ids, color_palette)
    if len(proportions) == 1:
        raise FlairInputDataError(f'no isoform of gene {args.gene_name} reaches --min_reads '
                                  f'{args.min_reads} in any sample of {args.counts_matrix}; check the '
                                  'gene name against the gene_id column, or lower --min_reads')

    usage_fig, panel = _usage_panel(sample_ids)
    _draw_usage_bars(panel, proportions, totals, sample_ids)
    _draw_usage_axes(panel, sample_ids)
    # both figures are built before either is written: the isoform BED is read for
    # the second, and a BED and a counts matrix of different runs left the usage PDF
    # on disk with no isoforms PDF beside it and the run reporting an error
    structures_fig = _plot_isoform_structures(args, keepiso)
    _save_figure(usage_fig, f'{prefix}_usage.pdf')
    _save_figure(structures_fig, f'{prefix}_isoforms.pdf')


def _run(args):
    "the plot, inside the error handler so a failure is reported as one line"
    check_option_ranges(args, count=('min_reads',))
    # before the counts are read, so a missing isoform BED is reported as the file that
    # is missing rather than as a gene that is not in the counts
    check_input_files({'isoform BED': args.isoforms, 'counts matrix': args.counts_matrix})
    plot_isoform_usage(args)


def main():
    args = cli.parseArgsWithLogging(build_parser())
    configure_logging()
    with cli.ErrorHandler():
        _run(args)


if __name__ == "__main__":
    main()
