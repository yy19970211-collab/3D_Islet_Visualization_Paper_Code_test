"""Rebuild the canonical machine-readable inputs (site_identity.csv, wave_events.csv)
from the Mathematica notebooks GCG_statistics_final.nb / CYN_statistics_final.nb.

Rules
-----
* A wave entry may be a single site ``k`` or a simultaneous-origin list ``{s1,...,sk}``;
  in the latter each site carries a 1/k initiation probability (sum = 1).
* ``r`` entries (encoded as the "<r>" token) are round initiations without a local
  origin identity -> round_r = 1, no origins.
* Site annotations come from the ``(* ... *)`` comment preceding each islet block;
  sites map to categories deltaFRCs / delta (delta-associated) or
  ndeltaFRCs / ndeltanF / ndelta (non-delta).
* 10G2nd / washout is not written out (excluded from the analysis).
"""
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'manual_labels' / 'source' / 'Figure_4'
OUT = ROOT / 'manual_labels' / 'derived'
SOURCE = 'nb annotation comment (regenerated 2026-09-23)'


# ----------------------------------------------------------------------------- notebook parsing
def load_nb_code(path):
    txt = Path(path).read_text(encoding='utf-8', errors='replace')
    out, i, n = [], 0, len(txt)
    while i < n:
        if txt[i] == '"':
            i += 1
            buf = []
            while i < n:
                if txt[i] == '\\' and i + 1 < n:
                    buf.append(txt[i:i + 2]); i += 2; continue
                if txt[i] == '"':
                    break
                buf.append(txt[i]); i += 1
            out.append(''.join(buf)); i += 1
        else:
            i += 1
    return ''.join(out)


def _parse_list(s, i):
    assert s[i] == '{'
    i += 1
    items = []
    while True:
        while i < len(s) and s[i] in ' ,\n':
            i += 1
        if s[i] == '}':
            return items, i + 1
        if s[i] == '{':
            sub, i = _parse_list(s, i)
            items.append(sub)
        else:
            j = i
            while j < len(s) and s[j] not in ' ,}':
                j += 1
            items.append(s[i:j]); i = j


def extract_assignments(code):
    assigns = {}
    for m in re.finditer(r'([A-Za-z][A-Za-z0-9]*)\s*=\s*\{', code):
        name = m.group(1)
        if name in assigns:
            continue
        try:
            lst, _ = _parse_list(code, code.index('{', m.start()))
        except Exception:
            continue
        assigns[name] = lst
    return assigns


def extract_ordered_events(code, assign_names):
    events = []
    for m in re.finditer(r'\(\*(.*?)\*\)', code, flags=re.S):
        events.append((m.start(), 'comment', m.group(1)))
    for m in re.finditer(r'([A-Za-z][A-Za-z0-9]*)\s*=\s*\{', code):
        if m.group(1) in assign_names:
            events.append((m.start(), 'assign', m.group(1)))
    return sorted(events)


# ----------------------------------------------------------------------------- name mapping
def parse_gcg(name):
    m = re.match(r'm(\d+)islet(\d+)(10G2nd|10Ggcg|10G)$', name)
    if m:
        return int(m.group(1)), int(m.group(2)), m.group(3)
    m = re.match(r'islet(\d+)(10G2nd|10Ggcg|10G)$', name)  # islet54 written without mouse prefix
    if m:
        return 5, int(m.group(1)), m.group(2)
    return None


def parse_cyn(name):
    m = re.match(r'islet(\d)(\d)(10G2nd|10Gcyn|10G)$', name)
    if m:
        return int(m.group(1)), int(m.group(2)), m.group(3)
    return None


def cond_of(suffix, drug):
    if suffix == '10G':
        return '10G'
    if suffix in ('10Ggcg', '10Gcyn'):
        return '10G+' + drug
    return '10G2nd'


# ----------------------------------------------------------------------------- annotations
CATEGORY = re.compile(r'(n\u03b4FRCs|\u03b4FRCs|n\u03b4nF|n\u03b4|\u03b4)')
DELTA_CATS = {'\u03b4FRCs', '\u03b4'}


def parse_annotation(text):
    """Return {site: category} from a comment string."""
    text = text.replace('\\[Delta]', '\u03b4')
    sites = {}
    for group in text.split(';'):
        if ':' not in group:
            continue
        left, right = group.split(':', 1)
        nums = re.findall(r'\d+', left)
        if not nums:
            continue
        m = CATEGORY.search(right)
        if not m:
            continue
        for n in nums:
            sites[int(n)] = m.group(1)
    return sites


def islet_annotations(path, parser, drug):
    code = load_nb_code(path)
    assigns = extract_assignments(code)
    mapping = {}
    for m in re.finditer(r'([A-Za-z][A-Za-z0-9]*)\s*=\s*\{', code):
        p = parser(m.group(1))
        if p:
            mapping.setdefault((p[0], p[1]), m.start())
    order = sorted(mapping.items(), key=lambda kv: kv[1])
    events = extract_ordered_events(code, set(assigns))
    comments = [(pos, val) for pos, kind, val in events if kind == 'comment']
    out = {}
    for (mouse, islet), pos in order:
        prev = [val for p, val in comments if p < pos]
        ann = None
        for val in reversed(prev):
            if parse_annotation(val):
                ann = parse_annotation(val)
                break
        out[(mouse, islet)] = ann or {}
    return out


# ----------------------------------------------------------------------------- build
def build():
    rows_ev, rows_id = [], []
    specs = [('GCG', DATA / 'GCG_statistics_final.nb', parse_gcg),
             ('CYN', DATA / 'CYN_statistics_final.nb', parse_cyn)]
    for drug, path, parser in specs:
        code = load_nb_code(path)
        assigns = extract_assignments(code)
        anns = islet_annotations(path, parser, drug)

        for name, lst in assigns.items():
            p = parser(name)
            if not p:
                continue
            mouse, islet, suffix = p
            cond = cond_of(suffix, drug)
            if cond == '10G2nd':
                continue
            label = 'M%d-I%d' % (mouse, islet)
            for idx, item in enumerate(lst, 1):
                if isinstance(item, list):
                    sites = sorted(int(x) for x in item)
                    rows_ev.append({'drug': drug, 'mouse': mouse, 'islet': label,
                                    'condition': cond, 'event_index': idx,
                                    'origin_raw': ','.join(str(s) for s in sites),
                                    'origins': ';'.join(str(s) for s in sites), 'round_r': 0})
                elif '<r' in str(item):
                    rows_ev.append({'drug': drug, 'mouse': mouse, 'islet': label,
                                    'condition': cond, 'event_index': idx,
                                    'origin_raw': '', 'origins': '', 'round_r': 1})
                else:
                    s = int(item)
                    rows_ev.append({'drug': drug, 'mouse': mouse, 'islet': label,
                                    'condition': cond, 'event_index': idx,
                                    'origin_raw': str(s), 'origins': str(s), 'round_r': 0})

        for (mouse, islet), sites in anns.items():
            label = 'M%d-I%d' % (mouse, islet)
            for site, cat in sorted(sites.items()):
                rows_id.append({'drug': drug, 'mouse': mouse, 'islet': label, 'site': site,
                                'category': cat, 'is_delta': int(cat in DELTA_CATS),
                                'source': SOURCE})

    ev = pd.DataFrame(rows_ev)
    idn = pd.DataFrame(rows_id).sort_values(['drug', 'mouse', 'islet', 'site'])

    ev.to_csv(OUT / 'wave_events.csv', index=False, lineterminator='\n')
    idn.to_csv(OUT / 'site_identity.csv', index=False, lineterminator='\n')

    # sanity: every referenced origin site must have an identity
    lut = {(r.drug, r.islet, r.site) for r in idn.itertuples()}
    missing = set()
    for r in ev[ev.round_r == 0].itertuples():
        for s in str(r.origins).split(';'):
            if (r.drug, r.islet, int(s)) not in lut:
                missing.add((r.drug, r.islet, int(s)))
    print('wave_events rows :', len(ev))
    print('site_identity rows:', len(idn))
    print('missing identities:', sorted(missing) if missing else 'none')
    print('islets with annotations:', idn.groupby(["drug", "islet"]).ngroups)
    if missing:
        raise SystemExit(f"Missing site identities: {sorted(missing)}")
    n_islets = idn.groupby(["drug", "islet"]).ngroups
    if len(ev) != 3502 or len(idn) != 212 or n_islets != 40:
        raise SystemExit(
            f"Unexpected manual input counts: events={len(ev)} (expected 3502), "
            f"sites={len(idn)} (expected 212), islets={n_islets} (expected 40)"
        )


if __name__ == '__main__':
    build()
