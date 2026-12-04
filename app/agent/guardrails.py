"""Checks applied to any LLM-written text before it can enter a report.

These are screening heuristics, NOT proof of correctness. Human review is still
required. Anything that fails is discarded in favour of the rule-based text.
"""
from __future__ import annotations

import json
import re

BANNED = [
    r"\bdiagnos(is|ed|es|tic)\b", r"\bprescri\w+", r"\btreat(ment)? with\b",
    r"\boutbreak (is )?(confirmed|declared)\b", r"\bis resistant to\b",
    r"\btransmission (is )?confirmed\b",
]
_NUMBER = re.compile(r"(?<![A-Za-z_])\d+(?:,\d{3})*(?:\.\d+)?")


def _numbers(text: str) -> set[float]:
    return {float(n.replace(",", "")) for n in _NUMBER.findall(text)}


def check(text: str, evidence: dict) -> list[str]:
    problems = []
    if not text or not text.strip():
        return ["empty response"]
    if len(text) > 4000:
        problems.append("response too long")
    for pattern in BANNED:
        if re.search(pattern, text, re.IGNORECASE):
            problems.append(f"unsupported claim pattern: {pattern}")
    unknown = _numbers(text) - _numbers(json.dumps(evidence))
    if unknown:
        problems.append(f"numbers not found in the evidence: {sorted(unknown)[:5]}")
    return problems
