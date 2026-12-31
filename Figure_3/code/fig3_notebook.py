"""Shared parsing helpers for the Figure 3 manual-scoring notebook.

The notebook stores wave-origin assignments as Mathematica lists
(``islet<id>10G`` = before ablation, ``islet<id>abla`` = after ablation).
An origin tied between several sites is stored as a nested list and contributes
``1 / len`` to each site (``countf``).  ``parse_notebook`` returns, per islet in
the source-table order, the before/after site-fraction dictionaries and the
number of scored waves.

Used by ``Sfigure_7`` to build the per-islet S7A panel tables from the same
manual labels as Figure 3C/3D.  The notebook and source table are shared manual
labels, read from ``Simplified_Code_SI/manual_labels/``.
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


def linearize(text: str) -> str:
    """Join the quoted string tokens of a Mathematica box expression."""
    text = text.replace("\\\r\n", "").replace("\\\n", "")
    return "".join(re.findall(r'"((?:[^"\\]|\\.)*)"', text, re.DOTALL))


def get_list(linear: str, name: str):
    """Extract the integer list assigned to ``name`` in linearised notebook text."""
    i = linear.index(name)
    j = linear.index("=", i)
    k = linear.index(";", j)
    cleaned = "".join(ch for ch in linear[j + 1:k] if ch in "0123456789,{}")
    return eval(cleaned.replace("{", "[").replace("}", "]"))


def countf(events):
    """Tie-weighted site counts and wave fractions -> (fractions, n_waves)."""
    counts: dict[int, float] = {}
    for e in events:
        if isinstance(e, list):
            for x in e:
                counts[x] = counts.get(x, 0.0) + 1.0 / len(e)
        else:
            counts[e] = counts.get(e, 0.0) + 1.0
    n = len(events)
    return {k: v / n for k, v in counts.items()}, n


def parse_notebook(src: pd.DataFrame, nb_path: Path) -> dict[str, dict]:
    """Parse before/after origin fractions for every islet in ``src``.

    ``src`` must have an ``islet`` column (cohort order); ``nb_path`` is the
    manual-scoring notebook.  Returns
    ``{islet: {"before": {site: fraction}, "after": {...},
               "n_before": int, "n_after": int}}``.
    """
    linear = linearize(Path(nb_path).read_text(encoding="utf-8", errors="replace"))
    out: dict[str, dict] = {}
    for islet in src["islet"]:
        base = "islet" + islet.replace("Islet_", "").replace("_", "")
        pb, n_before = countf(get_list(linear, base + "10G"))
        pa, n_after = countf(get_list(linear, base + "abla"))
        out[islet] = {"before": pb, "after": pa,
                      "n_before": n_before, "n_after": n_after}
    return out
