#!/usr/bin/env python3
"""Shared logic for linking clinical metadata (AFI/ARI Stata exports, keyed by
`enrolment_id`) to sequencing sample names, used by clinical_concordance.py
and merge_results_metadata.py.

Two known ID-format differences are normalized:
  1. Formatting: hyphens/case differ (e.g. "TBT-039" vs "TBT039").
  2. A doubled-letter site code in sequencing IDs not present in metadata
     (e.g. metadata "AIC" == sequencing "AICC").
Matches are made on the trailing "<3 letters>-<digits>" site/number fragment
of enrolment_id (e.g. "TBT-039" from "MLTP-DSM-TBT-039"), which usually
appears (in one of the two normalized forms above) in exactly one sequencing
sample name - but not always: a single enrolment_id can legitimately match
*multiple* sequencing samples (e.g. two separate specimens/draws from the
same patient, such as "MLTP-KWJ-004-BLD" and "MLTP-KWJ-004-6BLD"). Because of
this, build_matcher() returns a *list* of matches (usually length 1) rather
than picking one arbitrarily - do not silently take match(...)[0] and drop
the rest, or you will non-deterministically drop a real specimen (this
happened once already: iterating a `set` of sample names in Python has
randomized order across process runs, so "pick the first hit" silently
returned a different, incorrect single match on every run).
"""
from __future__ import annotations

import re


def norm(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", s.upper())


def site_num(enrolment_id: str) -> str | None:
    m = re.search(r"([A-Za-z]{3}-\d+)$", str(enrolment_id))
    return m.group(1) if m else None


def build_matcher(seq_samples: set[str]):
    """Returns a function mapping an enrolment_id to the sorted list of ALL
    matching sequencing sample names (usually one, sometimes more, possibly
    empty) - see module docstring for why this returns a list, not a
    single value."""
    seq_norm = {norm(s): s for s in seq_samples}
    sorted_items = sorted(seq_norm.items())  # deterministic iteration order

    def match(enrolment_id: str) -> list[str]:
        key = site_num(enrolment_id)
        if not key:
            return []
        kn = norm(key)
        hits = sorted(orig for n, orig in sorted_items if kn in n)
        if hits:
            return hits
        kn2 = re.sub(r"([A-Z])(\d)", r"\1\1\2", kn)  # metadata "AIC1" -> try "AICC1"
        return sorted(orig for n, orig in sorted_items if kn2 in n)

    return match
