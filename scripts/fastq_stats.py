"""Summary statistics for FASTQ files, used by reports/ltee-report.qmd.

A FASTQ record has four lines: header, sequence, '+', qualities.
Qualities are Phred+33 encoded (Illumina 1.8+).
"""

from itertools import islice
from pathlib import Path

import pandas as pd


def _records(path, max_reads):
    """Yield (sequence, quality) for the first max_reads reads of a FASTQ file."""
    with open(path) as fh:
        for _ in range(max_reads):
            record = list(islice(fh, 4))
            if len(record) < 4:
                return
            yield record[1].strip(), record[3].strip()


def count_reads(path):
    """Number of reads in a FASTQ file (the whole file)."""
    with open(path) as fh:
        return sum(1 for _ in fh) // 4


def summarize(path, max_reads=10000):
    """One row of read statistics for a FASTQ file.

    The read count covers the whole file; length, GC content and mean
    quality use the first max_reads reads.
    """
    lengths, gc, quality = [], [], []
    for seq, qual in _records(path, max_reads):
        lengths.append(len(seq))
        gc.append(100 * (seq.count("G") + seq.count("C")) / len(seq))
        quality.append(sum(ord(c) - 33 for c in qual) / len(qual))
    return {
        "file": Path(path).name,
        "reads": count_reads(path),
        "mean_length": sum(lengths) / len(lengths),
        "gc_percent": sum(gc) / len(gc),
        "mean_quality": sum(quality) / len(quality),
    }


def quality_by_position(path, max_reads=10000):
    """Mean Phred quality at each position (1-based) over the first max_reads reads."""
    totals, counts = [], []
    for _, qual in _records(path, max_reads):
        if len(qual) > len(totals):
            extra = len(qual) - len(totals)
            totals += [0] * extra
            counts += [0] * extra
        for i, c in enumerate(qual):
            totals[i] += ord(c) - 33
            counts[i] += 1
    return pd.Series(
        [t / n for t, n in zip(totals, counts)],
        index=pd.RangeIndex(1, len(totals) + 1, name="position"),
        name="mean_quality",
    )
