"""Variant calling with bcftools (bundled in pysam), filtering and marker matching."""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pysam
import pysam.bcftools

from .qc import InputError

MIN_QUAL = 30.0
MIN_DEPTH = 10
MIN_ALT_FRACTION_HAPLOID = 0.75


def call_variants(ref_path: str, bam: str, out_dir: str, ploidy: int = 1) -> str:
    if ploidy not in (1, 2):
        raise InputError("Ploidy must be 1 or 2.")
    out = Path(out_dir)
    ref = out / "reference.fa"
    if Path(ref_path).resolve() != ref.resolve():
        shutil.copyfile(ref_path, ref)
    pysam.faidx(str(ref))
    pileup, raw = str(out / "pileup.bcf"), str(out / "raw.vcf")
    pysam.bcftools.mpileup(
        "-Ou", "-f", str(ref), "-a", "FORMAT/AD,FORMAT/DP", "-d", "2000",
        "-q", "20", "-Q", "20", "-o", pileup, bam, catch_stdout=False,
    )
    pysam.bcftools.call("-mv", "--ploidy", str(ploidy), "-Ov", "-o", raw, pileup, catch_stdout=False)
    normed = str(out / "variants.vcf")
    pysam.bcftools.norm("-f", str(ref), "-m", "-any", "-Ov", "-o", normed, raw, catch_stdout=False)
    Path(pileup).unlink()
    return normed


def read_variants(vcf_path: str, ploidy: int = 1) -> list[dict]:
    variants = []
    with pysam.VariantFile(vcf_path) as vcf:
        for rec in vcf:
            if not rec.alts:
                continue
            sample = rec.samples[0]
            ad = sample.get("AD") or ()
            depth = sample.get("DP") or 0
            alt_reads = ad[1] if len(ad) > 1 and ad[1] is not None else 0
            fraction = alt_reads / depth if depth else 0.0
            qual = float(rec.qual or 0)
            reasons = []
            if qual < MIN_QUAL:
                reasons.append("low_quality")
            if depth < MIN_DEPTH:
                reasons.append("low_depth")
            if ploidy == 1 and fraction < MIN_ALT_FRACTION_HAPLOID:
                reasons.append("mixed_or_low_fraction")
            ref, alt = rec.ref, rec.alts[0]
            variants.append(
                {
                    "contig": rec.chrom,
                    "position": rec.pos,
                    "ref": ref,
                    "alt": alt,
                    "type": "SNV" if len(ref) == len(alt) == 1 else ("insertion" if len(alt) > len(ref) else "deletion" if len(ref) > len(alt) else "MNV"),
                    "quality": round(qual, 1),
                    "depth": int(depth),
                    "alt_fraction": round(fraction, 3),
                    "filter": "PASS" if not reasons else ";".join(reasons),
                    "marker": None,
                }
            )
    return variants


def match_markers(variants: list[dict], markers_csv: str | None) -> dict:
    """Exact match of PASS variants against a user-supplied, curated marker table."""
    if not markers_csv:
        return {"panel_supplied": False, "panel_size": 0, "matches": 0}
    required = {"contig", "position", "ref", "alt", "gene", "label", "source"}
    try:
        with open(markers_csv, newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh)
            if not required.issubset(reader.fieldnames or []):
                raise InputError(f"Marker CSV needs columns: {', '.join(sorted(required))}")
            panel = {(r["contig"], int(r["position"]), r["ref"].upper(), r["alt"].upper()): r for r in reader}
    except InputError:
        raise
    except (OSError, ValueError, TypeError, AttributeError) as exc:
        raise InputError(f"Could not read marker CSV: {exc}") from exc
    matches = 0
    for v in variants:
        row = panel.get((v["contig"], v["position"], v["ref"], v["alt"]))
        if row and v["filter"] == "PASS":
            v["marker"] = {k: row[k] for k in ("gene", "label", "source")}
            matches += 1
    return {"panel_supplied": True, "panel_size": len(panel), "matches": matches}
