"""Short-read alignment with minimap2 (mappy), producing a sorted, indexed BAM.

MVP note: paired files are aligned as independent single reads. Replace with
`minimap2 -ax sr R1 R2` or `bwa-mem2` for proper pair-aware alignment.
"""
from __future__ import annotations

from pathlib import Path

import mappy
import pysam

from .qc import InputError

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def load_reference(ref_path: str) -> dict[str, int]:
    contigs: dict[str, int] = {}
    try:
        with pysam.FastxFile(ref_path) as fh:
            for rec in fh:
                if rec.name in contigs:
                    raise InputError(f"Duplicate contig name in reference: {rec.name}")
                contigs[rec.name] = len(rec.sequence)
    except InputError:
        raise
    except (OSError, ValueError) as exc:
        raise InputError(f"Could not read reference FASTA: {exc}") from exc
    if not contigs or not all(contigs.values()):
        raise InputError("Reference FASTA is empty or invalid.")
    return contigs


def align(ref_path: str, fastqs: list[str], out_bam: str) -> dict:
    contigs = load_reference(ref_path)
    aligner = mappy.Aligner(ref_path, preset="sr")
    if not aligner:
        raise InputError("Could not build an index from the reference FASTA.")
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "unsorted"},
            "SQ": [{"SN": n, "LN": length} for n, length in contigs.items()],
            "RG": [{"ID": "rg1", "SM": "sample"}],
        }
    )
    ids = {name: i for i, name in enumerate(contigs)}
    unsorted = str(Path(out_bam).with_suffix(".unsorted.bam"))
    total = mapped = 0
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for file_no, fastq in enumerate(fastqs, start=1):
            with pysam.FastxFile(fastq) as fh:
                for rec in fh:
                    total += 1
                    hit = next((h for h in aligner.map(rec.sequence) if h.is_primary), None)
                    if hit is None:
                        continue
                    mapped += 1
                    seq, qual = rec.sequence, rec.quality
                    if hit.strand == -1:
                        seq, qual = seq.translate(_COMP)[::-1], qual[::-1]
                        lead, trail = len(seq) - hit.q_en, hit.q_st
                    else:
                        lead, trail = hit.q_st, len(seq) - hit.q_en
                    cigar = [(op, n) for n, op in hit.cigar]
                    if lead:
                        cigar.insert(0, (4, lead))  # soft clip
                    if trail:
                        cigar.append((4, trail))
                    aln = pysam.AlignedSegment(header)
                    aln.query_name = f"{rec.name}/{file_no}"
                    aln.query_sequence = seq
                    aln.query_qualities = pysam.qualitystring_to_array(qual)
                    aln.flag = 16 if hit.strand == -1 else 0
                    aln.reference_id = ids[hit.ctg]
                    aln.reference_start = hit.r_st
                    aln.mapping_quality = hit.mapq
                    aln.cigartuples = cigar
                    aln.set_tag("RG", "rg1")
                    out.write(aln)
    if mapped == 0:
        raise InputError("No reads aligned to this reference. Check that the reference matches the organism.")
    pysam.sort("-o", out_bam, unsorted)
    pysam.index(out_bam)
    Path(unsorted).unlink()

    covered = depth_sum = 0
    genome = sum(contigs.values())
    for line in pysam.depth("-a", out_bam).splitlines():
        d = int(line.rsplit("\t", 1)[1])
        depth_sum += d
        covered += d >= 10
    return {
        "total_reads": total,
        "mapped_reads": mapped,
        "pct_mapped": round(100 * mapped / total, 2),
        "reference_length": genome,
        "contigs": len(contigs),
        "mean_depth": round(depth_sum / genome, 2),
        "pct_genome_10x": round(100 * covered / genome, 2),
    }
