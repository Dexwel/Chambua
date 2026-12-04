"""Chambua on Streamlit. Research prototype, not for clinical use.

The API key is read from Streamlit secrets. It is never typed or shown on screen.
"""
from __future__ import annotations

import json
import logging
import os
import tempfile
import threading
from datetime import datetime, timezone
from pathlib import Path

import streamlit as st

from app.agent.orchestrator import run_analysis
from app.pipeline.qc import InputError
from app.report import render_report

DEMO = Path(__file__).parent / "data" / "demo"

st.set_page_config(page_title="Chambua", layout="wide")


def load_secrets() -> None:
    defaults = {"LLM_BASE_URL": "https://api.groq.com/openai/v1",
                "LLM_MODEL": "openai/gpt-oss-120b", "LLM_API_KEY": ""}
    for name, default in defaults.items():
        try:
            value = st.secrets.get(name, default)
        except FileNotFoundError:  # no secrets set: use the rule-based brief
            value = os.getenv(name, default)
        os.environ[name] = str(value)


@st.cache_resource
def run_lock() -> threading.Lock:
    return threading.Lock()  # one analysis at a time across all visitors


def analyse(files: dict | None, ploidy: int, label: str) -> None:
    """files=None runs the synthetic demo. Uploads are deleted after the run."""
    st.session_state.pop("run", None)
    progress = st.empty()

    def show(steps):
        progress.markdown("\n".join(
            f"- **{s['name']}**: {s['status']} {s['detail']}" for s in steps))

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        if files is None:
            reference = DEMO / "reference.fasta"
            reads = [DEMO / "sample_R1.fastq.gz", DEMO / "sample_R2.fastq.gz"]
            markers = DEMO / "markers.csv"
        else:
            def store(upload, stem):
                if upload is None:
                    return None
                suffix = ".gz" if upload.name.lower().endswith(".gz") else Path(upload.name).suffix
                path = tmp / (stem + suffix)
                path.write_bytes(upload.getbuffer())
                return path

            reads = [p for p in (store(files["r1"], "reads1"), store(files["r2"], "reads2")) if p]
            reference = store(files["ref"], "reference")
            markers = store(files["markers"], "markers")
        out = tmp / "out"
        try:
            with st.spinner("Running analysis..."), run_lock():
                result = run_analysis(str(out), str(reference), [str(p) for p in reads],
                                      str(markers) if markers else None, ploidy, label, on_step=show)
        except InputError as exc:
            st.error(str(exc))
            return
        except Exception:
            logging.exception("Analysis failed")
            st.error("Unexpected pipeline error. See the app logs.")
            return
        st.session_state["run"] = {"result": result,
                                   "vcf": (out / "variants.vcf").read_bytes(),
                                   "bam": (out / "aligned.bam").read_bytes()}


def show_results(run: dict) -> None:
    r = run["result"]
    a = r["alignment"]
    st.subheader("Results")
    values = [("Reads", f"{a['total_reads']:,}"), ("Mapped", f"{a['pct_mapped']}%"),
              ("Mean depth", f"{a['mean_depth']}x"),
              ("Passing variants", sum(v["filter"] == "PASS" for v in r["variants"])),
              ("Marker matches", r["markers"]["matches"])]
    for col, (name, value) in zip(st.columns(len(values)), values):
        col.metric(name, value)
    for flag in r["quality_flags"]:
        st.warning(flag)
    if not r["quality_flags"]:
        st.info("No automated quality warnings.")

    st.markdown("**Read quality by position (file 1)**")
    st.line_chart(r["qc"][0]["per_cycle_quality"], x_label="Read position", y_label="Mean quality")

    st.markdown("**Variants**")
    rows = [{**{k: v[k] for k in ("contig", "position", "ref", "alt", "type", "quality",
                                  "depth", "alt_fraction", "filter")},
             "marker": f"{v['marker']['gene']}: {v['marker']['label']}" if v["marker"] else "-"}
            for v in r["variants"]]
    st.dataframe(rows, hide_index=True)

    st.markdown("**Policy brief**")
    st.text(r["brief"]["text"])
    st.caption(f"Written by: {r['brief']['engine']}. {r['brief']['note']}")

    if r["review"]["status"] == "DRAFT":
        st.warning("DRAFT: needs human review.")
        with st.form("review"):
            reviewer = st.text_input("Reviewer name", max_chars=80)
            if st.form_submit_button("Mark as reviewed") and len(reviewer.strip()) >= 2:
                r["review"] = {"status": "REVIEWED", "reviewer": reviewer.strip(),
                               "reviewed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
                st.rerun()
    else:
        st.success(f"Reviewed by {r['review']['reviewer']}")

    downloads = [("Report (HTML)", render_report(r), "chambua-report.html"),
                 ("Variants (VCF)", run["vcf"], "chambua-variants.vcf"),
                 ("Results (JSON)", json.dumps(r, indent=2), "chambua-result.json"),
                 ("Alignment (BAM)", run["bam"], "chambua-aligned.bam")]
    for col, (name, data, filename) in zip(st.columns(len(downloads)), downloads):
        col.download_button(name, data, file_name=filename)


load_secrets()
st.title("Chambua")
st.caption("From sequence reads to a reviewable brief")
st.warning("Research prototype using small genomes. Not validated for clinical or public health "
           "decisions. Do not upload real patient or identifiable human data.")

if st.button("Run synthetic demo", type="primary"):
    analyse(None, 1, "SYNTHETIC demo sample")

with st.expander("Analyse your own files"):
    with st.form("upload"):
        files = {
            "r1": st.file_uploader("Reads FASTQ (R1)", type=["fastq", "fq", "gz"]),
            "r2": st.file_uploader("Reads FASTQ (R2, optional)", type=["fastq", "fq", "gz"]),
            "ref": st.file_uploader("Reference genome FASTA", type=["fasta", "fa", "fna"]),
            "markers": st.file_uploader("Marker list CSV (optional)", type=["csv"]),
        }
        ploidy = st.selectbox("Ploidy", [1, 2], format_func=lambda p: "Haploid" if p == 1 else "Diploid")
        label = st.text_input("Sample label (no personal identifiers)", "sample-01", max_chars=60)
        submitted = st.form_submit_button("Run analysis")
    if submitted:
        if files["r1"] and files["ref"]:
            analyse(files, ploidy, label.strip() or "sample")
        else:
            st.error("Add at least the R1 reads and a reference genome.")

if "run" in st.session_state:
    show_results(st.session_state["run"])
