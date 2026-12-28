"""GTF parser.  The fields of each record are checked: the column count, the
coordinates, the strand, the score, the frame, the ids and their white space, and
that a file with exon lines has transcript lines.  The attributes are GTF's,
key "value", not GFF3's key=value.
"""
import functools
import re
from enum import Enum
from typing import Optional
from collections import defaultdict
from flair.pycbio.sys import fileOps
from flair import FlairInputDataError, SeqRange
from flair.interval_index import IntervalIndex

# the nine columns of a GTF line, in order
(GTF_CHROM_COLUMN, GTF_SOURCE_COLUMN, GTF_FEATURE_COLUMN, GTF_START_COLUMN,
 GTF_END_COLUMN, GTF_SCORE_COLUMN, GTF_STRAND_COLUMN, GTF_FRAME_COLUMN,
 GTF_ATTRS_COLUMN) = range(9)
GTF_COLUMN_COUNT = 9

StrNone = Optional[str]
StrSetNone = Optional[set[str]]
Attrs = dict[str, str]


##
# Feature names. Use sets for filters
##
TRANSCRIPT_FEATURES = frozenset([
    'transcript', 'mRNA', 'lncRNA', 'miRNA',
    'ncRNA', 'rRNA', 'tRNA', 'snRNA', 'snoRNA',
    'processed_transcript', 'pseudogenic_transcript'
])

EXON_FEATURE = "exon"
EXON_FEATURES = frozenset([EXON_FEATURE])

CDS_FEATURE = "CDS"
CDS_FEATURES = frozenset([CDS_FEATURE])

START_CODON_FEATURE = "start_codon"
START_CODON_FEATURES = frozenset([START_CODON_FEATURE])

TRANSCRIPT_EXON_FEATURES = TRANSCRIPT_FEATURES | EXON_FEATURES | START_CODON_FEATURES

FLAIR_ATTRS = frozenset(('gene_id', 'gene_name', 'transcript_id'))
FLAIR_TRANSCRIPT_ATTRS = FLAIR_ATTRS | frozenset(('tag', ))

BASIC_ATTRS = frozenset(('gene_id', 'transcript_id'))

# a quoted value ends at the first quote that is not backslash escaped, so a value
# containing a quote, which bed_to_gtf writes escaped, is read back whole
_ALL_ATTR_RE = re.compile(r'(\w+)\s+(?:"((?:[^"\\]|\\.)*)"|([^;\s]+))')
_TAG_ATTR_RE = re.compile(r'(?:^|[^\w])tag\s+"([^"]*)"')

class GtfAttrsSet(Enum):
    """Selects which GTF attributes to parse.
    ALL parses every attribute; FLAIR parses only the attributes in FLAIR_ATTRS,
    which is faster for flair's use."""
    ALL = 'all'
    FLAIR = 'flair'
    BASIC = 'basic'


class GtfParseError(FlairInputDataError):
    """Error parsing a GTF record, which is an error in a file the user gave."""
    pass

class GtfIdError(KeyError):
    """GTF id lookup error"""
    pass

class GtfRecord:
    """Base GTF record.  A score or frame column of '.' is set to None, while a strand
    of '.' is kept, as the callers test for it.  Repeated attributes are converted to a
    list of values.  If attrs is specified, ownership is passed to this object.
    """
    def __init__(self, chrom: str, source: str, feature: str,
                 start: int, end: int, score: str, strand: str, frame: str, *,
                 attrs: Attrs = None,
                 gene_id: str = None, gene_name: str = None, transcript_id: str = None,
                 exon_number: int = None):
        self.chrom = chrom
        self.source = source
        self.feature = feature
        self.start = start  # 0-based
        self.end = end
        self.score = score
        self.strand = strand
        self.frame = frame

        # attrs is taken, not copied, as the class docstring states.  A caller that
        # keeps its dict and goes on using it will change this record
        self.attrs = attrs if attrs is not None else {}
        if gene_id is not None:
            if re.search(r'\s', gene_id):
                raise GtfParseError(f"white space not allowed in gene_id: {gene_id}; "
                                    "remove it from the GTF attribute")
            self.attrs['gene_id'] = gene_id
        if gene_name is not None:
            self.attrs['gene_name'] = gene_name
        if transcript_id is not None:
            if re.search(r'\s', transcript_id):
                raise GtfParseError(f"white space not allowed in transcript_id: {transcript_id}; "
                                    "remove it from the GTF attribute")
            self.attrs['transcript_id'] = transcript_id
        if exon_number is not None:
            self.attrs['exon_number'] = exon_number

    @property
    def gene_id(self):
        return self.attrs.get("gene_id")

    @gene_id.setter
    def gene_id(self, value):
        self.attrs['gene_id'] = value

    @property
    def gene_name(self):
        return self.attrs.get("gene_name")

    @property
    def transcript_id(self):
        return self.attrs.get("transcript_id")

    @property
    def exon_number(self):
        return self.attrs.get("exon_number")

    def __len__(self) -> int:
        return self.end - self.start

    @property
    def coords(self) -> SeqRange:
        """coordinates of sequence"""
        return SeqRange(self.chrom, self.start, self.end, self.strand)

    @property
    def coords_no_strand(self) -> SeqRange:
        """coordinates of sequence, without strand"""
        return SeqRange(self.chrom, self.start, self.end)

    def __str__(self) -> str:
        """Return GTF format line."""
        return _format_gtf_columns(self.chrom, self.source, self.feature, self.start, self.end,
                                   self.score, self.strand, self.frame, self.attrs)

def gtf_record_sort_key(rec):
    return (rec.chrom, rec.start, rec.end)

class GtfExon(GtfRecord):
    """GTF exon."""

    def __init__(self, chrom: str, source: str, feature: str, start: int, end: int,
                 score: str, strand: str, frame: str, *,
                 attrs: Attrs = None,
                 gene_id: str = None, gene_name: str = None, transcript_id: str = None,
                 exon_number: int = None):
        super().__init__(chrom, source, feature, start, end, score, strand, frame,
                         attrs=attrs, gene_id=gene_id, gene_name=gene_name, transcript_id=transcript_id,
                         exon_number=exon_number)

class GtfCDS(GtfRecord):
    """GTF CDS (coding sequence)."""

    def __init__(self, chrom: str, source: str, feature: str, start: int, end: int,
                 score: str, strand: str, frame: str, *,
                 attrs: Attrs = None,
                 gene_id: str = None, gene_name: str = None, transcript_id: str = None,
                 exon_number: int = None):
        super().__init__(chrom, source, feature, start, end, score, strand, frame,
                         attrs=attrs, gene_id=gene_id, gene_name=gene_name, transcript_id=transcript_id,
                         exon_number=exon_number)

class GtfStartCodon(GtfRecord):
    """GTF start codon (start of coding sequence)."""

    def __init__(self, chrom: str, source: str, feature: str, start: int, end: int,
                 score: str, strand: str, frame: str, *,
                 attrs: Attrs = None,
                 gene_id: str = None, gene_name: str = None, transcript_id: str = None,
                 exon_number: int = None):
        super().__init__(chrom, source, feature, start, end, score, strand, frame,
                         attrs=attrs, gene_id=gene_id, gene_name=gene_name, transcript_id=transcript_id,
                         exon_number=exon_number)

class GtfTranscript(GtfRecord):
    """GTF transcript with exons."""
    def __init__(self, chrom: str, source: str, feature: str, start: int, end: int,
                 score: str, strand: str, frame: str, *,
                 attrs: Attrs = None,
                 gene_id: str = None, gene_name: str = None, transcript_id: str = None,
                 exon_number: int = None):
        super().__init__(chrom, source, feature, start, end, score, strand, frame,
                         attrs=attrs, gene_id=gene_id, gene_name=gene_name, transcript_id=transcript_id,
                         exon_number=exon_number)

        self.exons: list[GtfExon] = []
        self.cds_recs: list[GtfCDS] = []
        self.start_codon = None

    def add_exon(self, exon: GtfExon) -> None:
        """Add exon to transcript."""
        self.exons.append(exon)

    def add_cds(self, cds: GtfCDS) -> None:
        """Add CDS to transcript."""
        self.cds_recs.append(cds)

    def sort_children(self) -> None:
        self.exons.sort(key=gtf_record_sort_key)
        self.cds_recs.sort(key=gtf_record_sort_key)

class GtfData:
    """Data from a GTF file: a container of GtfTranscript objects and their children.
    There are no gene objects, as GTF does not require gene records."""
    def __init__(self, gtf_file=None):
        self.gtf_file = gtf_file  # saved for error messages
        self.transcripts = []
        self.transcripts_by_id: dict[str, GtfTranscript] = {}
        # transcripts by chrom then range overlap.
        self.transcripts_by_range = defaultdict(IntervalIndex)

    def add_transcript(self, transcript: GtfTranscript):
        if transcript.transcript_id in self.transcripts_by_id:
            raise GtfParseError(f"duplicate transcript id '{transcript.transcript_id}'; each transcript id "
                                "must appear on the lines of one transcript only")
        self.transcripts.append(transcript)
        self.transcripts_by_id[transcript.transcript_id] = transcript
        self.transcripts_by_range[transcript.chrom].add(transcript.start, transcript.end, transcript)

    def get_transcript(self, transcript_id):
        """return transcript for id or None if not found"""
        return self.transcripts_by_id.get(transcript_id)

    def fetch_transcript(self, transcript_id):
        """return transcript for id or error if not found"""
        try:
            return self.transcripts_by_id[transcript_id]
        except KeyError as exc:
            raise GtfIdError(f"unknown transcript id '{transcript_id}'") from exc

    def iter_transcript_ids(self):
        return self.transcripts_by_id.keys()

    def get_chroms(self):
        """get a sorted list of the chrom names"""
        return sorted(self.transcripts_by_range.keys())

    def iter_overlap_transcripts(self, chrom, start, end, *, strand=None):
        """Generator overlapping transcripts, optionally filtering for strand"""
        # get, not [chrom]: transcripts_by_range is a defaultdict, so indexing it with
        # an absent chrom inserted an empty index and get_chroms then reported it
        index = self.transcripts_by_range.get(chrom)
        if index is not None:
            for transcript in index.overlap(start, end):
                if (strand is None) or (transcript.strand == strand):
                    yield transcript

    def iter_overlap_transcripts_sr(self, seq_range):
        """Generator overlapping transcripts given a SeqRange object,
        optionally filtering for strand."""
        yield from self.iter_overlap_transcripts(seq_range.name, seq_range.start, seq_range.end,
                                                 strand=seq_range.strand)

    def build_indexes(self):
        """build the range indexes now, rather than on first use, so processes forked
        afterwards share them"""
        for index in self.transcripts_by_range.values():
            index.build()

    def subset_for_region(self, chrom, start, end):
        """Return a new GtfData with transcripts overlapping [start, end) on chrom.
        Transcript objects are shared, not copied."""
        sub = GtfData(self.gtf_file)
        for transcript in self.iter_overlap_transcripts(chrom, start, end):
            sub.add_transcript(transcript)
        return sub


def _numeric_attr_value(value: str):
    "an unquoted attribute value as the number it is, or the string it is not"
    try:
        return float(value) if '.' in value else int(value)
    except ValueError:
        return value


def _parse_attribute_match(match: re.Match) -> tuple[str, str | int | float]:
    """Parse a single attribute match into key-value pair, converting
    unquote values to int or float if possible"""
    key, quoted_value, unquoted_value = match.groups()
    if quoted_value is not None:
        return key, unescape_attr_value(quoted_value)
    return key, _numeric_attr_value(unquoted_value)

def _parse_tags(attrs_str: str) -> list[str]:
    """The tag attribute values, which may repeat, as a list.  GTF transcripts are
    expected to have these, so the list is set even when empty."""
    return _TAG_ATTR_RE.findall(attrs_str)

def _parse_all_attributes(attrs_str: str, record_type: str, attr_re=_ALL_ATTR_RE) -> Attrs:
    """Parse GTF attributes string into dict."""
    attrs = {}
    for attr_str in attr_re.finditer(attrs_str):
        key, value = _parse_attribute_match(attr_str)
        if key in attrs:
            if not isinstance(attrs[key], list):
                attrs[key] = [attrs[key]]  # convert to list
            attrs[key].append(value)
        else:
            attrs[key] = value

    if record_type in TRANSCRIPT_FEATURES:
        attrs['tag'] = _parse_tags(attrs_str)
    return attrs

def _is_name_char(ch: str) -> bool:
    return ch.isalnum() or (ch == '_')

def _prev_non_space(attrs_str: str, idx: int):
    "the character before idx, skipping spaces, or None at the start of the string"
    idx -= 1
    while (idx >= 0) and attrs_str[idx].isspace():
        idx -= 1
    return attrs_str[idx] if idx >= 0 else None

def _inside_quoted_value(attrs_str: str, idx: int) -> bool:
    """Is idx inside a quoted value: the quotes before it are unbalanced.  An escaped
    quote is part of a value rather than the end of one."""
    quotes = attrs_str.count('"', 0, idx) - attrs_str.count('\\"', 0, idx)
    return (quotes % 2) == 1


def _is_attr_key_at(attrs_str: str, idx: int, key: str) -> bool:
    """Is key at idx a whole attribute name?  False for the tail of a longer name
    such as gene_id inside ref_gene_id, for the head of one such as gene_id inside
    gene_id_version, for a name not followed by the white space a GTF attribute puts
    before its value, as gene_id="G1", and for a match inside a quoted value, as the
    transcript_id of gene_name "weird; transcript_id BOGUS"."""
    end = idx + len(key)
    if (end >= len(attrs_str)) or not attrs_str[end].isspace():
        return False
    if _prev_non_space(attrs_str, idx) not in (None, ';'):
        return False
    return not _inside_quoted_value(attrs_str, idx)

def _find_attr_key(attrs_str: str, key: str) -> int:
    "Index of key as a whole attribute name, or -1 when not found."
    idx = attrs_str.find(key)
    while (idx >= 0) and not _is_attr_key_at(attrs_str, idx, key):
        idx = attrs_str.find(key, idx + 1)
    return idx

def _skip_spaces(attrs_str: str, idx: int) -> int:
    while (idx < len(attrs_str)) and attrs_str[idx].isspace():
        idx += 1
    return idx

def unescape_attr_value(value: str) -> str:
    "a quoted attribute value with its backslash escapes taken off"
    return re.sub(r'\\(.)', r'\1', value) if '\\' in value else value


def _quoted_attr_value(attrs_str: str, start: int):
    "the value from start to the first quote that is not backslash escaped"
    end = start
    while end < len(attrs_str):
        if attrs_str[end] == '\\':
            end += 2
        elif attrs_str[end] == '"':
            return unescape_attr_value(attrs_str[start:end])
        else:
            end += 1
    return None

def _unquoted_attr_value(attrs_str: str, start: int):
    """an unquoted value, as a number where it is one, which is what
    _parse_attribute_match makes of it: the two parsers are of one GTF syntax, and an
    unquoted id is rejected by the same check whichever read it"""
    end = start
    while (end < len(attrs_str)) and (attrs_str[end] != ';') and not attrs_str[end].isspace():
        end += 1
    return _numeric_attr_value(attrs_str[start:end]) if end > start else None

def find_attr_value(attrs_str: str, key: str):
    """The value of one GTF attribute, as a str, or None when the key is absent.
    Quoted and unquoted values are both taken, as _ALL_ATTR_RE takes them.  Only a
    whole attribute name matches, so transcript_id is not read from
    ref_transcript_id."""
    idx = _find_attr_key(attrs_str, key)
    if idx < 0:
        return None
    val_idx = _skip_spaces(attrs_str, idx + len(key))
    if val_idx >= len(attrs_str):
        return None
    elif attrs_str[val_idx] == '"':
        return _quoted_attr_value(attrs_str, val_idx + 1)
    else:
        return _unquoted_attr_value(attrs_str, val_idx)

def _parse_named_attributes(attrs_str: str, record_type: str, *, keys, with_tags) -> Attrs:
    """Parse only the named attributes, with str.find() rather than the regex of
    _parse_all_attributes.  With with_tags, a transcript record also gets its tag
    list, which is not one named value."""
    attrs = {}
    for key in keys:
        value = find_attr_value(attrs_str, key)
        if value is not None:
            attrs[key] = value
    if with_tags and (record_type in TRANSCRIPT_FEATURES):
        attrs['tag'] = _parse_tags(attrs_str)
    return attrs


_ATTRS_SET_TO_PARSER = {
    GtfAttrsSet.ALL: _parse_all_attributes,
    GtfAttrsSet.FLAIR: functools.partial(_parse_named_attributes, keys=FLAIR_ATTRS, with_tags=True),
    GtfAttrsSet.BASIC: functools.partial(_parse_named_attributes, keys=BASIC_ATTRS, with_tags=False),
}


def _parse_coordinates(start_str: str, end_str: str) -> tuple[int, int]:
    try:
        start = int(start_str) - 1  # Convert to 0-based
        end = int(end_str)
    except ValueError as exc:
        raise GtfParseError(f"invalid coordinates '{start_str}' '{end_str}'; GTF columns 4 and 5 are "
                            "the integer start and end of the feature") from exc
    if start >= end:
        raise GtfParseError(f"start coordinate '{start_str}' is past end coordinate '{end_str}'; "
                            "a GTF feature is written on the forward strand, start first")
    return start, end

def _parse_strand(strand: str) -> str:
    if strand not in {'+', '-', '.'}:
        raise GtfParseError(f"invalid strand '{strand}'; GTF column 7 is '+', '-' or '.'")
    return strand

def _parse_score(score_str: str) -> float | None:
    try:
        if score_str == '.':
            return None
        else:
            return float(score_str)
    except Exception as exc:
        raise GtfParseError(f"invalid score '{score_str}'; GTF column 6 is a number or '.'") from exc

def _parse_frame(frame_str: str) -> int | None:
    try:
        if frame_str == '.':
            return None
        else:
            frame = int(frame_str)
    except Exception as exc:
        raise GtfParseError(f"invalid frame '{frame_str}'; GTF column 8 is 0, 1, 2 or '.'") from exc

    if not (0 <= frame <= 2):
        raise GtfParseError(f"frame {frame} is out of range; GTF column 8 is 0, 1, 2 or '.'")
    return frame


def _gtf_record_class(feature):
    if feature in TRANSCRIPT_FEATURES:
        return GtfTranscript
    elif feature == EXON_FEATURE:
        return GtfExon
    elif feature == CDS_FEATURE:
        return GtfCDS
    elif feature == START_CODON_FEATURE:
        return GtfStartCodon
    else:
        return GtfRecord


_ID_WHITESPACE_RE = re.compile(r'\s')


def _check_id_value(key, val):
    """An unquoted numeric value is parsed as an int, which has no place in an id
    and cannot be searched for white space."""
    if not isinstance(val, str):
        raise GtfParseError(f"{key} must be quoted: {val!r}")
    if _ID_WHITESPACE_RE.search(val):
        raise GtfParseError(f"white space not allowed in {key}: {val!r}")


def _check_id_whitespace(attrs):
    for key in ('gene_id', 'transcript_id'):
        val = attrs.get(key)
        if val is not None:
            _check_id_value(key, val)


def _check_transcript_id(attrs, feature):
    """A transcript or exon record names its transcript.  A GFF3's attributes,
    ID=...;Parent=..., match none of the GTF forms, so its records parse with no ids at
    all and collide on a transcript_id of None rather than failing on their syntax."""
    if (feature in TRANSCRIPT_EXON_FEATURES) and (attrs.get('transcript_id') is None):
        raise GtfParseError(f'{feature} record has no transcript_id attribute; flair reads GTF attributes, '
                            'gene_id "GENE"; transcript_id "TRANSCRIPT";, so a GFF3, whose attributes are '
                            'ID=...;Parent=..., must be converted to GTF first')


def _parse_gtf_line(line: str, include_features: StrSetNone, attrs_parser) -> GtfRecord:
    """Parse a single GTF line into a GtfRecord or derived class."""
    # drop excluded features before stripping and splitting the whole line; in
    # GENCODE, CDS, UTR, and codon lines are over 40% of the file
    if include_features is not None:
        parts = line.split('\t', 3)
        if len(parts) == 4 and parts[GTF_FEATURE_COLUMN] not in include_features:
            return None
    # skip empty and comments
    line = line.rstrip()
    if (len(line) == 0) or line.startswith('#'):
        return None

    fields = line.split('\t')
    if len(fields) != GTF_COLUMN_COUNT:
        raise GtfParseError(f"expected 9 tab-separated fields, got {len(fields)}; the file is not GTF, "
                            "or its fields are separated by spaces")
    feature = fields[GTF_FEATURE_COLUMN]
    if (include_features is not None) and (feature not in include_features):
        return None

    start, end = _parse_coordinates(fields[GTF_START_COLUMN], fields[GTF_END_COLUMN])
    attrs = attrs_parser(fields[GTF_ATTRS_COLUMN], feature)
    _check_id_whitespace(attrs)
    _check_transcript_id(attrs, feature)

    cls = _gtf_record_class(feature)
    return cls(chrom=fields[GTF_CHROM_COLUMN],
               source=fields[GTF_SOURCE_COLUMN],
               feature=feature,
               start=start,
               end=end,
               score=_parse_score(fields[GTF_SCORE_COLUMN]),
               strand=_parse_strand(fields[GTF_STRAND_COLUMN]),
               frame=_parse_frame(fields[GTF_FRAME_COLUMN]),
               attrs=attrs)

def escape_attr_value(value: str) -> str:
    """a quoted attribute value with its backslashes and quotes escaped, which
    unescape_attr_value takes off again: a quote in a gene id or in a FLAIR BED column
    ended the value, and the rest of it was read as further attributes"""
    return value.replace('\\', '\\\\').replace('"', '\\"')


def _format_attr(key, value):
    if isinstance(value, (int, float)):
        return f'{key} {value};'
    else:
        return f'{key} "{escape_attr_value(str(value))}";'

def _format_attr_key_val(key, value):
    attr_strs = []
    if isinstance(value, list):
        for value_n in value:
            attr_strs.append(_format_attr(key, value_n))
    else:
        attr_strs = [_format_attr(key, value)]
    return attr_strs

def _format_attrs(attrs):
    """Build list of key=val, one entry per value of a repeated key"""
    attrs_strs = []
    for key, value in attrs.items():
        attrs_strs += _format_attr_key_val(key, value)
    return ' '.join(attrs_strs)

def _str_or_dot(val):
    return str(val) if val is not None else '.'

def _format_gtf_columns(chrom, source, feature, start, end, score, strand, frame,
                        attrs) -> str:
    """Return GTF format line."""

    # Join all fields with tabs
    fields = [chrom, source, feature, str(start + 1), str(end),
              _str_or_dot(score), _str_or_dot(strand), _str_or_dot(frame),
              _format_attrs(attrs)]
    return '\t'.join(fields)

def _gtf_records_of(fh, gtf_file, include_features, attrs_parser, chroms):
    """the records of an open GTF, those on chroms when it is given, with the file name
    and line number on a parse error"""
    for line_num, line in enumerate(fh, start=1):
        if (chroms is None) or (line.split('\t', 1)[0] in chroms):
            try:
                rec = _parse_gtf_line(line, include_features, attrs_parser)
            except GtfParseError as exc:
                raise GtfParseError(f"{gtf_file}:{line_num}: invalid GTF record") from exc
            if rec is not None:
                yield rec


def _gtf_record_iter(gtf_file: str, include_features, attrs_parser, chroms=None):
    """Internal: iterate parsed GTF records using an attribute parser callable,
    given chroms, only those on them, skipping the others' lines before parsing"""
    with fileOps.opengz(gtf_file) as fh:
        yield from _gtf_records_of(fh, gtf_file, include_features, attrs_parser, chroms)

def gtf_record_parser(gtf_file: str, *, include_features: StrSetNone = None, attrs: GtfAttrsSet = GtfAttrsSet.FLAIR):
    """Parse GTF file, yields GtfRecord GtfTranscript, GtfExon, or GtfCDS objects.
    File maybe compressed"""
    yield from _gtf_record_iter(gtf_file, include_features, _ATTRS_SET_TO_PARSER[attrs])


def _dedup_gene_exons(transcript_to_exons):
    """The distinct exons of a gene, one GtfExon per coordinate.  GtfExon has no
    __eq__, so putting the records straight into a set kept one copy per transcript
    that used the exon."""
    by_coords = {}
    for exons in transcript_to_exons.values():
        for exon in exons:
            by_coords.setdefault((exon.chrom, exon.start, exon.end, exon.strand), exon)
    return set(by_coords.values())


def _gene_juncs(transcript_to_exons):
    "the junctions of a gene, as (donor, acceptor) coordinate pairs"
    juncs = set()
    for exons in transcript_to_exons.values():
        exons.sort(key=lambda x: (x.start, x.end))
        for i in range(len(exons) - 1):
            juncs.add((exons[i].end, exons[i + 1].start))
    return juncs


def load_gtf_to_gene_data(gtf_file):
    gene_to_transcript_to_exons = {}
    for rec in _gtf_record_iter(gtf_file, include_features=frozenset(['exon']), attrs_parser=_ATTRS_SET_TO_PARSER[GtfAttrsSet.BASIC]):
        if isinstance(rec, GtfExon):
            if rec.gene_id not in gene_to_transcript_to_exons:
                gene_to_transcript_to_exons[rec.gene_id] = {}
            if rec.transcript_id not in gene_to_transcript_to_exons[rec.gene_id]:
                gene_to_transcript_to_exons[rec.gene_id][rec.transcript_id] = []
            gene_to_transcript_to_exons[rec.gene_id][rec.transcript_id].append(rec)
    gene_to_exons, gene_to_juncs = {}, {}
    for gene in gene_to_transcript_to_exons:
        gene_to_exons[gene] = _dedup_gene_exons(gene_to_transcript_to_exons[gene])
        gene_to_juncs[gene] = _gene_juncs(gene_to_transcript_to_exons[gene])
    return gene_to_exons, gene_to_juncs


def _overlaps_regions(rec, regions_by_chrom):
    return any(rec.start < region.end and region.start < rec.end for region in regions_by_chrom[rec.chrom])


def _load_gtf_records(gtf_file, gtf_data, transcript_id_to_exons, transcript_id_to_cds_recs, transcript_id_to_start_codons, include_features, attrs_parser,
                      regions_by_chrom=None, transcript_ids_read=None):
    """load the records into gtf_data and the dicts; returns the number of transcript
    records read.  transcript_ids_read takes the id of every transcript line, those
    the region filter drops as well, so that an exon line of a transcript the file
    never declares can be distinguished from one the filter dropped"""
    chroms = None if regions_by_chrom is None else set(regions_by_chrom)
    transcripts_read = 0
    for rec in _gtf_record_iter(gtf_file, include_features, attrs_parser, chroms):
        if isinstance(rec, GtfTranscript):
            transcripts_read += 1
            if transcript_ids_read is not None:
                transcript_ids_read.add(rec.transcript_id)
            if (regions_by_chrom is None) or _overlaps_regions(rec, regions_by_chrom):
                gtf_data.add_transcript(rec)
        elif isinstance(rec, GtfExon):
            transcript_id_to_exons[rec.transcript_id].append(rec)
        elif isinstance(rec, GtfCDS):
            transcript_id_to_cds_recs[rec.transcript_id].append(rec)
        elif isinstance(rec, GtfStartCodon):
            transcript_id_to_start_codons[rec.transcript_id] = _five_prime_start_codon(
                transcript_id_to_start_codons[rec.transcript_id], rec)
    return transcripts_read


def _five_prime_start_codon(kept, rec):
    """Of a transcript's start codon records, the 5' one.  A start codon split across
    an intron has a record for each piece; the CDS begins at the 5' piece (the lower
    start on +, the higher end on -), which is the first in GENCODE's order.  Keeping
    the last record put the CDS start one or two bases into the codon, in the
    downstream exon, and the ORF in the wrong frame."""
    if kept is None:
        return rec
    if rec.strand == '-':
        return rec if rec.end > kept.end else kept
    return rec if rec.start < kept.start else kept

def _check_exon_span(gtf_file, transcript):
    """A transcript's line must span its exon lines: the range index and the region
    filter are of the line's own start and end, while the annotation takes the span
    from the exons, so a line narrower than its exons is dropped from a region it
    reaches."""
    exon_start = transcript.exons[0].start
    exon_end = max(exon.end for exon in transcript.exons)
    if (exon_start < transcript.start) or (exon_end > transcript.end):
        raise GtfParseError(
            f"{gtf_file}: transcript {transcript.transcript_id} is {transcript.start + 1}-"
            f"{transcript.end} on its transcript line and {exon_start + 1}-{exon_end} over its "
            "exon lines; the transcript line states the span of the transcript")


def _check_exons_disjoint(gtf_file, transcript):
    """A transcript's exons are the parts of it that are spliced together, so they do
    not overlap.  An exon inside another gives a junction whose start is past its end,
    which every step after this takes for a splice site, and which reached a bare
    AssertionError naming neither the file nor the transcript."""
    for exon, next_exon in zip(transcript.exons, transcript.exons[1:]):
        if next_exon.start < exon.end:
            raise GtfParseError(
                f"{gtf_file}: transcript {transcript.transcript_id} has exons "
                f"{exon.start + 1}-{exon.end} and {next_exon.start + 1}-{next_exon.end}, "
                "which overlap")


def _add_children(gtf_file, transcript, exons, cds_recs, start_codon):
    if exons is not None:
        for exon in exons:
            transcript.add_exon(exon)
    if cds_recs is not None:
        for cds_rec in cds_recs:
            transcript.add_cds(cds_rec)
    transcript.start_codon = start_codon

    transcript.sort_children()
    if len(transcript.exons) > 0:
        _check_exons_disjoint(gtf_file, transcript)
        _check_exon_span(gtf_file, transcript)


def _resolve_gtf_records(gtf_file, gtf_data, transcript_id_to_exons, transcript_id_to_cds_recs, transcript_id_to_start_codons):
    """add exon and CDS records to transcripts and sort.  The exons of the transcripts
    the region filter dropped are dropped with them, rather than retained until the parse
    returns: a region of one locus read every exon line of its chromosome"""
    kept = set()
    for transcript in gtf_data.transcripts:
        kept.add(transcript.transcript_id)
        _add_children(gtf_file, transcript,
                      transcript_id_to_exons.get(transcript.transcript_id),
                      transcript_id_to_cds_recs.get(transcript.transcript_id),
                      transcript_id_to_start_codons.get(transcript.transcript_id))
    for transcript_id in set(transcript_id_to_exons) - kept:
        del transcript_id_to_exons[transcript_id]


def _undeclared_transcripts(transcript_id_to_exons, transcript_ids_read):
    "the ids that appear on exon lines and on no transcript line"
    return sorted(set(transcript_id_to_exons) - transcript_ids_read)


def _transcripts_without_exons(gtf_data):
    "the transcripts declared by a transcript line with no exon line of their own"
    return sorted(transcript.transcript_id for transcript in gtf_data.transcripts
                  if len(transcript.exons) == 0)


def _names_some_of(ids, limit=5):
    "the first few of a list of ids, for an error message"
    return ', '.join(ids[:limit]) + ('' if len(ids) <= limit else ', ...')


def _check_transcripts_found(gtf_file, transcript_id_to_exons, transcript_ids_read, include_features):
    """A transcript the file declares on one kind of line and not the other is dropped
    by the parse, so the run reads a shorter annotation than the file states."""
    if (include_features is not None) and not ({'transcript', 'exon'} <= set(include_features)):
        return
    undeclared = _undeclared_transcripts(transcript_id_to_exons, transcript_ids_read)
    if len(undeclared) > 0:
        raise GtfParseError(f"{gtf_file}: {len(undeclared)} transcript ids appear on exon lines and on "
                            f"no transcript line ({_names_some_of(undeclared)}); add the transcript "
                            "lines, or build the GTF with a tool that writes them")


def _check_transcripts_have_exons(gtf_file, gtf_data):
    "a transcript line with no exon lines, which no output of the run contains"
    without = _transcripts_without_exons(gtf_data)
    if len(without) > 0:
        raise GtfParseError(f"{gtf_file}: {len(without)} transcripts have a transcript line and no exon "
                            f"lines ({_names_some_of(without)}); a transcript is the exons it is "
                            "spliced from, so it is left out of the annotation without them")


def gtf_data_parser(gtf_file, *, include_features: StrSetNone = None, attrs: GtfAttrsSet = GtfAttrsSet.FLAIR,
                    regions=None):
    """parse a GTF file into a GtfData object.  Use attrs=GtfAttrsSet.FLAIR
    to only parse the four attributes used by flair for faster loading.  Given
    regions, SeqRanges, only the transcripts overlapping one are kept, whole, and
    other chromosomes' lines aren't parsed, much faster for a few loci."""
    # must save up exons and CDS, as sorting of GTF files is not required
    gtf_data = GtfData(gtf_file)
    transcript_id_to_exons = defaultdict(list)
    transcript_id_to_cds_recs = defaultdict(list)
    transcript_id_to_start_codons = defaultdict(lambda: None)
    regions_by_chrom = None
    if regions is not None:
        regions_by_chrom = defaultdict(list)
        for region in regions:
            regions_by_chrom[region.name].append(region)
    transcript_ids_read = set()
    _load_gtf_records(gtf_file, gtf_data, transcript_id_to_exons, transcript_id_to_cds_recs, transcript_id_to_start_codons,
                      include_features, _ATTRS_SET_TO_PARSER[attrs], regions_by_chrom, transcript_ids_read)
    _check_transcripts_found(gtf_file, transcript_id_to_exons, transcript_ids_read, include_features)
    _resolve_gtf_records(gtf_file, gtf_data, transcript_id_to_exons, transcript_id_to_cds_recs, transcript_id_to_start_codons)
    _check_transcripts_have_exons(gtf_file, gtf_data)
    return gtf_data

def gtf_write_row(gtf_fh, chrom, source, feature, start, end, score, strand, frame, *,
                  gene_id=None, gene_name=None, transcript_id=None, attrs=None):
    """
    Write a row of a GTF without creating a GtfRecord object.  Handle score, strand, frame being
    None.
    """
    # Individual attributes override attrs
    merged = attrs.copy() if attrs is not None else {}
    if gene_id is not None:
        merged['gene_id'] = gene_id
    if gene_name is not None:
        merged['gene_name'] = gene_name
    if transcript_id is not None:
        merged['transcript_id'] = transcript_id

    print(_format_gtf_columns(chrom, source, feature, start, end, score, strand, frame, merged),
          file=gtf_fh)
