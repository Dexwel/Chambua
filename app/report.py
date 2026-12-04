"""Self-contained HTML report. Every dynamic value is escaped."""
from __future__ import annotations

from html import escape


def e(value) -> str:
    return escape(str(value))


def _table(headers: list[str], rows: list[list]) -> str:
    head = "".join(f"<th>{e(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{e(c)}</td>" for c in r) + "</tr>" for r in rows)
    return f"<div class='scroll'><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"


def render_report(r: dict) -> str:
    review = r["review"]
    status = ("DRAFT: not reviewed. Do not use for decisions." if review["status"] == "DRAFT"
              else f"Reviewed by {review['reviewer']} on {review['reviewed_utc']}")
    a = r["alignment"]
    qc_rows = [[i, q["reads"], q["mean_quality"], q["pct_q30"], q["pct_gc"]] for i, q in enumerate(r["qc"], 1)]
    var_rows = [[v["contig"], v["position"], v["ref"], v["alt"], v["type"], v["quality"], v["depth"],
                 v["alt_fraction"], v["filter"],
                 f"{v['marker']['gene']}: {v['marker']['label']} [{v['marker']['source']}]" if v["marker"] else "-"]
                for v in r["variants"]]
    flags = "".join(f"<li>{e(f)}</li>" for f in r["quality_flags"]) or "<li>No automated warnings.</li>"
    p = r["provenance"]
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Chambua report: {e(r['sample_label'])}</title>
<style>body{{font:15px/1.55 system-ui,sans-serif;max-width:900px;margin:32px auto;padding:0 16px;color:#14231d;background:#fff}}
h1,h2{{color:#0b5d43}}.status{{border:1px solid #b45309;color:#92400e;padding:10px 14px;border-radius:6px}}
table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{border-bottom:1px solid #dde5e1;padding:6px 8px;text-align:left}}
.scroll{{overflow-x:auto}}.brief{{white-space:pre-wrap}}small{{color:#5b6b64;word-break:break-all}}</style></head><body>
<h1>Chambua genomic analysis report</h1>
<p>Sample: <b>{e(r['sample_label'])}</b> &middot; Created {e(r['created_utc'])} &middot; Ploidy {e(r['ploidy'])}</p>
<p class="status">{e(status)}</p>
<h2>Part 1. Policy brief</h2><div class="brief">{e(r['brief']['text'])}</div>
<p><small>Written by: {e(r['brief']['engine'])}. {e(r['brief']['note'])}</small></p>
<h2>Part 2. Technical results</h2><h3>Read quality</h3>
{_table(['File','Reads','Mean Q','% Q30','% GC'], qc_rows)}
<h3>Alignment</h3>
{_table(['% mapped','Mean depth','% genome at 10x','Reference length'], [[a['pct_mapped'], a['mean_depth'], a['pct_genome_10x'], a['reference_length']]])}
<h3>Quality warnings</h3><ul>{flags}</ul>
<h3>Variants</h3>
{_table(['Contig','Position','Ref','Alt','Type','QUAL','Depth','Alt fraction','Filter','Marker'], var_rows) if var_rows else '<p>No variants were called.</p>'}
<h2>Provenance and limits</h2>
<p><small>mappy {e(p['mappy'])}; pysam {e(p['pysam'])} (HTSlib/SAMtools {e(p['samtools_htslib'])}).<br>
Reference SHA-256: {e(p['input_sha256']['reference'])}<br>Reads SHA-256: {e(', '.join(p['input_sha256']['reads']))}</small></p>
<p>Research prototype. Not validated for clinical, diagnostic or outbreak-response use. Paired files are aligned as single reads.
No functional annotation, structural variant calling, contamination screening or adapter trimming is performed.</p>
</body></html>"""
