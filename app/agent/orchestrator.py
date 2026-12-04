"""The agent harness: a fixed, auditable plan of tools with quality gates.

The MVP plan is deterministic on purpose. An LLM planner can later choose among
registered tools, but quality gates and the audit log should stay in code.
"""
from __future__ import annotations

import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import mappy
import pysam

from ..pipeline.align import align
from ..pipeline.qc import InputError, fastq_qc
from ..pipeline.variants import call_variants, match_markers, read_variants
from ..report import render_report
from .interpreter import build_evidence, interpret

PLAN = [
    ("qc", "Quality control"),
    ("align", "Align reads to reference"),
    ("call", "Call and filter variants"),
    ("interpret", "Draft interpretation"),
    ("report", "Write report"),
]


def _sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def quality_gates(qc: list[dict], alignment: dict | None = None) -> list[str]:
    flags = []
    if any(q["mean_quality"] < 25 for q in qc):
        flags.append("Mean base quality is below 25.")
    if alignment:
        if alignment["pct_mapped"] < 80:
            flags.append("Fewer than 80% of reads aligned; check reference choice and contamination.")
        if alignment["mean_depth"] < 20:
            flags.append("Mean depth is below 20x.")
        if alignment["pct_genome_10x"] < 90:
            flags.append("Less than 90% of the reference has 10x coverage; variants may be missed.")
    return flags


def run_analysis(
    run_dir: str, reference: str, fastqs: list[str], markers: str | None = None,
    ploidy: int = 1, sample_label: str = "sample",
    on_step: Callable[[list[dict]], None] | None = None,
) -> dict:
    out = Path(run_dir)
    out.mkdir(parents=True, exist_ok=True)
    steps = [{"id": i, "name": n, "status": "pending", "seconds": None, "detail": ""} for i, n in PLAN]

    def notify() -> None:
        if on_step:
            on_step([dict(s) for s in steps])

    def execute(step_id: str, fn: Callable, describe: Callable[[object], str]):
        step = next(s for s in steps if s["id"] == step_id)
        step["status"] = "running"
        notify()
        start = time.perf_counter()
        try:
            result = fn()
        except Exception:
            step["status"] = "failed"
            notify()
            raise
        step.update(status="done", seconds=round(time.perf_counter() - start, 2), detail=describe(result))
        notify()
        return result

    qc = execute("qc", lambda: [fastq_qc(f) for f in fastqs],
                 lambda r: f"{sum(q['reads'] for q in r)} reads checked")
    if any(q["mean_quality"] < 15 for q in qc):
        raise InputError("Analysis stopped: mean base quality is below 15.")

    bam = str(out / "aligned.bam")
    alignment = execute("align", lambda: align(reference, fastqs, bam),
                        lambda r: f"{r['pct_mapped']}% mapped, {r['mean_depth']}x mean depth")

    def _call():
        found = read_variants(call_variants(reference, bam, str(out), ploidy), ploidy)
        return found, match_markers(found, markers)

    variants, marker_summary = execute(
        "call", _call, lambda r: f"{sum(v['filter'] == 'PASS' for v in r[0])} passing of {len(r[0])} called")

    flags = quality_gates(qc, alignment)
    evidence = build_evidence(qc, alignment, variants, marker_summary, flags)
    brief = execute("interpret", lambda: interpret(evidence), lambda r: f"Engine: {r['engine']}")

    result = {
        "sample_label": sample_label,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "ploidy": ploidy,
        "qc": qc,
        "alignment": alignment,
        "variants": variants,
        "markers": marker_summary,
        "quality_flags": flags,
        "brief": brief,
        "review": {"status": "DRAFT", "reviewer": None, "reviewed_utc": None},
        "provenance": {
            "mappy": mappy.__version__,
            "pysam": pysam.__version__,
            "samtools_htslib": pysam.__samtools_version__,
            "input_sha256": {
                "reference": _sha256(reference),
                "reads": [_sha256(f) for f in fastqs],
                "markers": _sha256(markers) if markers else None,
            },
        },
        "steps": steps,
    }

    def _write():
        (out / "report.html").write_text(render_report(result), encoding="utf-8")
        return True

    execute("report", _write, lambda _: "Draft report ready for human review")
    save(out, result)
    return result


def save(out: Path, result: dict) -> None:
    (out / "report.html").write_text(render_report(result), encoding="utf-8")
    (out / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
