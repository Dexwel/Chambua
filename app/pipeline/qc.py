"""FASTQ validation and basic quality control (Phred+33)."""
from __future__ import annotations

import pysam

MAX_CYCLES = 1000


class InputError(ValueError):
    """Raised when an input file cannot be analysed."""


def fastq_qc(path: str) -> dict:
    reads = bases = q_sum = q30 = gc = n_count = 0
    cyc_sum = [0] * MAX_CYCLES
    cyc_n = [0] * MAX_CYCLES
    min_len, max_len = None, 0
    try:
        with pysam.FastxFile(path) as fh:
            for rec in fh:
                if rec.quality is None or len(rec.quality) != len(rec.sequence):
                    raise InputError("Not a valid FASTQ: missing or mismatched quality string.")
                seq = rec.sequence.upper()
                quals = rec.get_quality_array()
                length = len(seq)
                reads += 1
                bases += length
                q_sum += sum(quals)
                q30 += sum(q >= 30 for q in quals)
                gc += seq.count("G") + seq.count("C")
                n_count += seq.count("N")
                min_len = length if min_len is None else min(min_len, length)
                max_len = max(max_len, length)
                for i, q in enumerate(quals[:MAX_CYCLES]):
                    cyc_sum[i] += q
                    cyc_n[i] += 1
    except InputError:
        raise
    except (OSError, ValueError) as exc:
        raise InputError(f"Could not read FASTQ file: {exc}") from exc
    if reads == 0 or bases == 0:
        raise InputError("The FASTQ file contains no reads.")
    return {
        "reads": reads,
        "bases": bases,
        "min_length": min_len,
        "max_length": max_len,
        "mean_quality": round(q_sum / bases, 2),
        "pct_q30": round(100 * q30 / bases, 2),
        "pct_gc": round(100 * gc / bases, 2),
        "pct_n": round(100 * n_count / bases, 3),
        "per_cycle_quality": [round(cyc_sum[i] / cyc_n[i], 2) for i in range(min(max_len, MAX_CYCLES))],
    }
