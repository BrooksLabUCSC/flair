"""
Genome partitioning and parallel execution.  A partition is a unit of work, a cluster
is a unit of meaning; dev/design/clusters-and-partitions.md states what may depend on
which.

Manages per-region Partition objects, each with a temporary working directory
and the annotation data for its region, and runs a user-supplied function on
each partition.
"""
import gc
import os
import shutil
import time
import pipettor
from flair import FlairError, FlairToolError, SeqRange
from flair.io_utils import program_failed_msg
from flair.process_pool import ProcessPool
from flair.run_logging import child_log_level_opt, report_task_done, start_task_progress
from flair import thread_share
from flair.output_compress import compressed_path
from flair.pycbio.hgdata.bed import BedReader
from flair.pycbio.sys import fileOps

# the full annotation data of each PartitionRunner, keyed by its work_dir.  The
# pool workers are forked, so they inherit this and subset their own region,
# rather than the main process subsetting and pickling every region up front,
# which took minutes, or pickling the full data into every task
_shared_data = {}
# the keyword arguments of the run() in progress, shared by all its tasks
_run_kwargs = {}

# what the tasks of the run() in progress are called in its progress lines
_run_what = 'partition'


COPY_BUFFER_SIZE = 1024 * 1024 * 10


def _copy_part(in_fh, combined_fh):
    "one partition file, whole"
    shutil.copyfileobj(in_fh, combined_fh, COPY_BUFFER_SIZE)


def _copy_header_part(in_fh, combined_fh, part_path, header):
    """One part of a file whose parts each begin with the same header line, which the
    joined file keeps once.  Returns the header, the first part's.  The first line
    was dropped from every part after the first without being read: a part that was
    written with no header line gave its first row of data to be dropped instead, and
    where the first part was the empty one the joined file had no header at all."""
    line = in_fh.readline()
    if line == b'':
        return header       # an empty part has no header and nothing to copy
    if header is None:
        combined_fh.write(line)
        header = line
    elif line != header:
        raise FlairError(f'{part_path}: its first line is not the header its earlier parts have.\n'
                         f'  header: {header.decode(errors="replace").rstrip()[:200]}\n'
                         f'  found:  {line.decode(errors="replace").rstrip()[:200]}')
    _copy_part(in_fh, combined_fh)
    return header


def combine_temp_files_by_suffix(output, temp_prefixes, suffixes, *, headers=(), compress=False):
    """Join each partition file into one.  A suffix named in headers is a TSV whose
    parts each contain the header, so the joined file keeps one of them.  With
    compress, the joined file is written under compressed_path, for a caller whose
    joined files are the run's outputs rather than intermediates it rewrites later."""
    for filesuffix in suffixes:
        _combine_suffix(output, temp_prefixes, filesuffix, filesuffix in headers, compress)


def _copy_one_part(in_fh, combined_fh, part_path, has_header, header):
    "one part appended to the joined file, returning the header the next part must match"
    if not has_header:
        _copy_part(in_fh, combined_fh)
        return header
    return _copy_header_part(in_fh, combined_fh, part_path, header)


def _copy_part_file(combined_fh, part_path, has_header, header):
    with open(part_path, 'rb') as in_fh:
        return _copy_one_part(in_fh, combined_fh, part_path, has_header, header)


def _combine_parts(combined_fh, temp_prefixes, filesuffix, has_header):
    "each partition's part of one suffix, appended in partition order"
    header = None
    for temp_prefix in temp_prefixes:
        header = _copy_part_file(combined_fh, temp_prefix + filesuffix, has_header, header)


def _combine_suffix(output, temp_prefixes, filesuffix, has_header, compress):
    with _open_combined(output + filesuffix, compress) as combined_fh:
        _combine_parts(combined_fh, temp_prefixes, filesuffix, has_header)

def _open_combined(path, compress):
    # written through a temporary file in the same directory, so a joined file
    # appears under its name only when it is complete
    return fileOps.AtomicFileOpen(compressed_path(path) if compress else path, 'wb')


class Partition:
    """A single genome region with a temporary directory.

    Attributes:
        region:    SeqRange for this partition
        temp_dir:  per-partition working directory (created on construction)

    The region's GtfData and JunctionCorrector are subset from the runner's full
    data on demand, in the process that runs the partition.
    """
    def __init__(self, region, temp_dir, data_key):
        self.region = region
        self.temp_dir = temp_dir
        self._data_key = data_key
        os.makedirs(temp_dir, exist_ok=True)

    def _subset(self, name):
        """The region's part of one of the runner's shared data, or None when the
        runner was given none.  A data key the runner never registered means this
        process did not inherit the shared data, which would otherwise look like a
        run with no annotation and no junction correction."""
        shared = _shared_data.get(self._data_key)
        if shared is None:
            raise FlairError(f"no shared data for {self._data_key}; a partition must run in the process "
                             f"that built its PartitionRunner, or in one forked from it")
        data = shared.get(name)
        if data is None:
            return None
        return data.subset_for_region(self.region.name, self.region.start, self.region.end)

    def load_gtf_data(self):
        """Return the GtfData for this region, or None if the runner has none."""
        return self._subset('gtf_data')

    def load_junction_corrector(self):
        """Return the JunctionCorrector for this region, or None if the runner has none."""
        return self._subset('junction_corrector')

    def temp_path(self, suffix):
        """Return a path inside this partition's temp_dir with the given suffix."""
        return os.path.join(self.temp_dir, suffix)

    @property
    def file_prefix(self):
        """Base path prefix for output files inside temp_dir."""
        return self.temp_path(region_file_name(self.region))

    def output_path(self, name):
        """Return the path for a named output file inside temp_dir.

        E.g. partition.output_path('reads.fasta')
             -> temp_dir/chr12-0-133275309.reads.fasta
        """
        return self.file_prefix + '.' + name

    def __repr__(self):
        return f"Partition({self.region.name}:{self.region.start}-{self.region.end}, temp_dir={self.temp_dir!r})"


def _item_name(item):
    """the task's item for its progress line, which for the samples of a manifest is
    the row of one, whose first field is its name"""
    value = item[0]
    return str(value[0] if isinstance(value, (tuple, list)) else value)


def _report_partition_done(partition, weight, item, start_time):
    "one line as a partition finishes, with its region, its size and its time"
    region = partition.region
    named = '' if item is None else f', {_item_name(item)}'
    report_task_done(_run_what, f'{region.name}:{region.start}-{region.end}{named}, {weight} items',
                     start_time)


def _call_partition_func(packed):
    partition, weight, func, item = packed
    func_kwargs = _run_kwargs if item is None else dict(_run_kwargs, item=item[0])
    thread_share.task_start(weight)
    start_time = time.time()
    try:
        func(partition=partition,
             gtf_data=partition.load_gtf_data(),
             junction_corrector=partition.load_junction_corrector(),
             **func_kwargs)
        _report_partition_done(partition, weight, item, start_time)
    finally:
        thread_share.task_done()


def _read_region_counts(fh, regions, item_counts):
    "each region of flair partition's BED4, with the item count of its extra column"
    for bed in BedReader(fh, numStdCols=4):
        regions.append(SeqRange(bed.chrom, bed.chromStart, bed.chromEnd))
        item_counts.append(int(bed.extraCols[0]))


def run_flair_partition(bam_files, annot_gtf, threads, *, region_bed=None, min_partition_items=0):
    """Run flair_partition and return a list of SeqRanges and a list of the number of
    input items in each.  No read and no annotated transcript crosses a partition, as
    a partition is a cluster of items that overlap.  Given region_bed, only the
    partitions over its regions, which flair_partition expands over the reads and
    transcripts that overlap them; min_partition_items is not used then, as it would
    count only the items read in the regions"""
    cmd = ['flair_partition',
           f'--threads={threads}',
           child_log_level_opt()]
    cmd += [f'--bam={bam_file}' for bam_file in bam_files]
    cmd += ([f'--region_bed={region_bed}'] if region_bed is not None
            else [f'--min_partition_items={min_partition_items}'])
    if annot_gtf is not None:
        cmd += [f'--gtf={annot_gtf}']
    cmd += ['/dev/stdout']
    regions, item_counts = [], []
    try:
        with pipettor.Popen(cmd) as fh:
            _read_region_counts(fh, regions, item_counts)
    except pipettor.ProcessException as exc:
        raise FlairToolError(program_failed_msg([cmd], exc)) from exc
    return regions, item_counts


class PartitionRunner:
    """A set of genome partitions, each with a temporary directory.

    Construction creates the per-partition temp directories under work_dir and
    keeps the annotation data, which each partition subsets for its region when it
    runs.  Call run() to apply a function to each partition.
    """
    def __init__(self, regions, work_dir, *, gtf_data=None, junction_corrector=None, threads=1, weights=None):
        """
        Args:
            regions: iterable of SeqRange objects
            work_dir: root directory; per-partition subdirectories are created here
            gtf_data: GtfData to subset per region, or None
            junction_corrector:  JunctionCorrector to subset per region, or None
            threads: number of parallel workers used by run()
            weights: optional size of each region, such as its number of reads;
                larger regions run first and get more of the idle threads
        """
        os.makedirs(work_dir, exist_ok=True)
        self.work_dir = work_dir
        self.threads = threads
        regions = list(regions)
        self.weights = list(weights) if weights is not None else [1] * len(regions)
        if len(self.weights) != len(regions):
            raise FlairError(f"{len(regions)} regions but {len(self.weights)} weights; PartitionRunner "
                             f"takes one weight per region, or none at all")
        # indexes are built here, in the parent, so forked workers share them
        # rather than each building, and so copying, its own
        for data in (gtf_data, junction_corrector):
            if data is not None:
                data.build_indexes()
        _shared_data[work_dir] = {'gtf_data': gtf_data, 'junction_corrector': junction_corrector}
        self.partitions = [Partition(region, _region_temp_dir(work_dir, region), work_dir)
                           for region in regions]

    def release(self):
        """Drop the data the workers were forked with, once the last run() is done.
        It is the annotation and the junction corrector, over a gigabyte for a human
        annotation, which were kept to the end of the run."""
        _shared_data.pop(self.work_dir, None)

    def __iter__(self):
        return iter(self.partitions)

    def __len__(self):
        return len(self.partitions)

    def run(self, func, *, items=None, what='partition', **kwargs):
        """Run func for each partition, in parallel if threads > 1 (set at construction).
        what names the tasks in the progress lines, for a caller with more than one
        stage of them.

        func is called with the following keyword arguments:
            partition      -- Partition for this region; provides region,
                              temp_dir, output_path(), and file_prefix
            gtf_data       -- GtfData subset for the region, or None
            junction_corrector -- JunctionCorrector subset for the region, or None
            **kwargs       -- any additional keyword arguments passed to run()

        Given items, such as samples, func runs once for each partition and item,
        given that one as item, so the items of one partition run in parallel too.

        Side effects (e.g. writing files to partition.temp_dir) are the
        expected pattern; return values from func are discarded.
        """
        # largest partitions first, assigned one at a time, so the big ones don't
        # run alone at the end; programs run by the partitions, such as
        # minimap2, borrow threads left idle, more for larger partitions
        # the arguments every task shares reach the forked workers as a global, not
        # pickled into each task, which for a genome cut into hundreds of partitions
        # took longer than the partitions themselves
        global _run_kwargs, _run_what
        _run_kwargs = kwargs
        _run_what = what
        # an item goes in a tuple, so None is no item
        packed = sorted(((p, w, func, item) for p, w in zip(self.partitions, self.weights)
                         for item in ([(i,) for i in items] if items is not None else [None])),
                        key=lambda x: x[1], reverse=True)
        thread_share.init(self.threads, len(packed), max(self.weights, default=1))
        start_task_progress(len(packed))

        if self.threads == 1:
            for p in packed:
                _call_partition_func(p)
        else:
            # objects existing at the fork go to the collector's permanent
            # generation, so collections in the workers don't visit them; visiting
            # writes to each object, which copied the whole annotation into every
            # worker
            gc.freeze()
            try:
                with ProcessPool(self.threads) as pool:
                    pool.run(_call_partition_func, packed)
            finally:
                gc.unfreeze()


def region_file_name(region):
    "the name a region's directory, and the files inside it, are built from"
    return f"{region.name}-{region.start}-{region.end}"


def _region_temp_dir(work_dir, region):
    return os.path.join(work_dir, region_file_name(region))


def partition_regions(genome_aligned_bam, annot_gtf, threads, region_bed=None):
    """The regions to run in parallel, each a cluster of reads and annotated transcripts
    that overlap, so no read and no transcript crosses one and a partition is the same
    whatever else is run.  Given region_bed, only the clusters its ranges reach.
    Returns a list of SeqRanges and a list of their sizes, for PartitionRunner."""
    return run_flair_partition([genome_aligned_bam], annot_gtf, threads, region_bed=region_bed)
