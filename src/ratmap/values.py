"""Reading region values from CSV and turning them into the numbers that get coloured.

Table layout (one row per region, header names are case-insensitive)::

    region,value,p
    Hippocampus,0.42,0.003

or, for two groups (fold change computed for you)::

    region,control,treated,p
    Hippocampus,2.1,9.2,0.00004

Optional columns: ``hemisphere`` (left / right / both, for per-hemisphere values), ``p`` (turned into
stars), ``sig`` (stars or text you supply yourself), ``note`` (shown in the interactive viewer).
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path

__all__ = ["Entry", "Values", "read_values", "TRANSFORMS", "p_to_stars"]

TRANSFORMS = {
    "none": "the value itself",
    "fold": "fold change B/A, coloured on a log2 scale and labelled as 2.0x",
    "log2fold": "log2(B/A)",
    "percent": "percent change 100*(B-A)/A",
    "difference": "difference B-A",
}

_ALIASES = {
    "region": ("region", "structure", "roi", "area", "name"),
    "hemisphere": ("hemisphere", "hemi", "side"),
    "p": ("p", "p_value", "pvalue", "p-value", "pval", "q", "fdr"),
    "sig": ("sig", "significance", "stars"),
    "note": ("note", "notes", "comment"),
}


@dataclass
class Entry:
    region: str
    hemisphere: str  # "" (both), "L" or "R"
    value: float  # the number on the colour scale (log2 for fold)
    display: str  # how the value is written in figures
    sig: str = ""
    detail: str = ""
    raw: dict = field(default_factory=dict)

    @property
    def key(self) -> str:
        return self.region + ({"L": " (left)", "R": " (right)"}.get(self.hemisphere, ""))


@dataclass
class Values:
    entries: list[Entry]
    transform: str
    label: str  # default colour-bar label
    groups: tuple[str, str] | None = None
    source: str = ""

    @property
    def center(self) -> float | None:
        return 0.0 if self.transform in ("fold", "log2fold", "percent", "difference") else None


def p_to_stars(p: float, thresholds=(0.05, 0.01, 0.001, 0.0001)) -> str:
    n = sum(p < t for t in thresholds)
    return "*" * n if n else "ns"


def _num(s: str, where: str) -> float:
    s = (s or "").strip().replace("−", "-")
    if s == "":
        return math.nan
    try:
        return float(s)
    except ValueError:
        raise ValueError(f"{where}: {s!r} is not a number") from None


def _fmt(v: float) -> str:
    if v == 0 or not math.isfinite(v):
        return f"{v:g}"
    return f"{v:.3g}" if 1e-3 <= abs(v) < 1e5 else f"{v:.2e}"


def _find(cols: dict[str, str], key: str) -> str | None:
    for a in _ALIASES[key]:
        if a in cols:
            return cols[a]
    return None


def read_values(path, value_column: str | None = None, groups: tuple[str, str] | list[str] | None = None,
                transform: str | None = None, p_thresholds=(0.05, 0.01, 0.001, 0.0001),
                allow_missing_values: bool = False) -> Values:
    """Read a values table.

    * ``groups=("control", "treated")`` reads those two columns and defaults to ``transform="fold"``.
    * otherwise the value column is ``value_column``, a column named ``value``, or the only numeric column.
    * ``allow_missing_values=True`` accepts a region-only table (for categorical maps).
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig")
    sample = text[:4096]
    dialect = "excel-tab" if sample.count("\t") > sample.count(",") else "excel"
    rows = list(csv.DictReader(text.splitlines(), dialect=dialect))
    if not rows:
        raise ValueError(f"{path}: no rows")
    cols = {c.strip().lower(): c for c in rows[0].keys() if c is not None}
    rcol = _find(cols, "region")
    if rcol is None:
        raise ValueError(f"{path}: needs a 'region' column (found: {', '.join(cols.values())})")
    hcol, pcol, scol, ncol = (_find(cols, k) for k in ("hemisphere", "p", "sig", "note"))
    used = {c for c in (rcol, hcol, pcol, scol, ncol) if c}

    def col(name):
        c = cols.get(name.strip().lower())
        if c is None:
            raise ValueError(f"{path}: no column {name!r} (found: {', '.join(cols.values())})")
        return c

    gcols = None
    if groups:
        if isinstance(groups, str):
            groups = [g.strip() for g in groups.split(",")]
        if len(groups) != 2:
            raise ValueError("groups needs exactly two column names: reference,comparison")
        gcols = []
        for g in groups:
            c = cols.get(g.strip().lower()) or cols.get(g.strip().lower() + "_mean") or cols.get("mean_" + g.strip().lower())
            if c is None:
                raise ValueError(f"{path}: no column {g!r} or {g + '_mean'!r} (found: {', '.join(cols.values())})")
            gcols.append(c)
        transform = transform or "fold"
        vcol = None
    else:
        if value_column:
            vcol = col(value_column)
        elif "value" in cols:
            vcol = cols["value"]
        else:
            cand = [c for c in cols.values() if c not in used
                    and all(_is_num(r.get(c, "")) for r in rows) and any((r.get(c) or "").strip() for r in rows)]
            if len(cand) == 1:
                vcol = cand[0]
            elif not cand and allow_missing_values:
                vcol = None
            elif not cand:
                raise ValueError(f"{path}: no numeric value column; add a 'value' column or two group columns")
            else:
                raise ValueError(f"{path}: several numeric columns ({', '.join(cand)}); choose one with "
                                 f"--value-column, or give two with --groups A,B")
        transform = transform or "none"
    if transform not in TRANSFORMS:
        raise ValueError(f"unknown transform {transform!r}; choose from {', '.join(TRANSFORMS)}")

    entries, seen = [], set()
    for k, r in enumerate(rows, start=2):
        name = (r.get(rcol) or "").strip()
        if not name or name.startswith("#"):
            continue
        where = f"{path.name} line {k}"
        hemi = ""
        if hcol:
            h = (r.get(hcol) or "").strip().lower()
            hemi = {"l": "L", "left": "L", "lh": "L", "r": "R", "right": "R", "rh": "R",
                    "": "", "both": "", "bilateral": "", "b": ""}.get(h)
            if hemi is None:
                raise ValueError(f"{where}: hemisphere {r.get(hcol)!r} must be left, right or both")
        if (name, hemi) in seen:
            raise ValueError(f"{where}: region {name!r}{' ' + hemi if hemi else ''} appears twice")
        seen.add((name, hemi))
        detail = ""
        if gcols:
            a, b = _num(r.get(gcols[0]), where), _num(r.get(gcols[1]), where)
            if math.isnan(a) or math.isnan(b):
                raise ValueError(f"{where}: missing group value")
            detail = f"{groups[0]} {_fmt(a)} → {groups[1]} {_fmt(b)}"
            v, disp = _transform(a, b, transform, where)
        elif vcol:
            x = _num(r.get(vcol), where)
            if math.isnan(x):
                raise ValueError(f"{where}: missing value for {name!r}")
            v, disp = _transform_single(x, transform, where)
        else:
            v, disp = math.nan, ""
        sig = ""
        if scol and (r.get(scol) or "").strip():
            sig = r[scol].strip()
        elif pcol and (r.get(pcol) or "").strip():
            pv = _num(r.get(pcol), where)
            sig = p_to_stars(pv, p_thresholds)
            detail = (detail + "; " if detail else "") + f"p = {pv:.2g}"
        if ncol and (r.get(ncol) or "").strip():
            detail = (detail + "; " if detail else "") + r[ncol].strip()
        entries.append(Entry(name, hemi, v, disp, sig, detail, dict(r)))
    if not entries:
        raise ValueError(f"{path}: no regions")
    return Values(entries, transform, _label(transform, groups, vcol), tuple(groups) if gcols else None, str(path))


def _is_num(s) -> bool:
    s = (s or "").strip().replace("−", "-")
    if s == "":
        return True
    try:
        float(s)
        return True
    except ValueError:
        return False


def _transform(a: float, b: float, t: str, where: str) -> tuple[float, str]:
    if t in ("fold", "log2fold"):
        if a <= 0 or b <= 0:
            raise ValueError(f"{where}: fold change needs positive group values (got {a:g}, {b:g})")
        l2 = math.log2(b / a)
        return (l2, f"{b / a:.2f}×") if t == "fold" else (l2, f"{l2:+.2f}")
    if t == "percent":
        if a == 0:
            raise ValueError(f"{where}: percent change with a reference value of 0")
        pc = 100 * (b - a) / a
        return pc, f"{pc:+.0f}%"
    if t == "difference":
        return b - a, f"{b - a:+.3g}"
    if t == "none":
        raise ValueError("transform 'none' needs a single value column, not two groups")
    raise AssertionError(t)


def _transform_single(x: float, t: str, where: str) -> tuple[float, str]:
    if t == "none":
        return x, _fmt(x)
    if t == "fold":  # the column already holds ratios
        if x <= 0:
            raise ValueError(f"{where}: a fold change must be positive (got {x:g})")
        return math.log2(x), f"{x:.2f}×"
    if t == "log2fold":
        return x, f"{x:+.2f}"
    if t == "percent":
        return x, f"{x:+.0f}%"
    if t == "difference":
        return x, f"{x:+.3g}"
    raise AssertionError(t)


def _label(t: str, groups, vcol) -> str:
    if groups:
        a, b = groups
        return {"fold": f"Fold change ({b} / {a})", "log2fold": f"log$_2$ fold change ({b} / {a})",
                "percent": f"% change ({b} vs {a})", "difference": f"Difference ({b} − {a})"}[t]
    return {"none": vcol or "Value", "fold": "Fold change", "log2fold": "log$_2$ fold change",
            "percent": "% change", "difference": "Difference"}[t]
