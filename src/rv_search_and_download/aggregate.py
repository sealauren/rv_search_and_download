"""For every host with at least one downloaded RV table
(downloaded_rv_tables/<host>/*.csv, written by download.py), combine those
tables into a single analysis-ready file:

  - Standardizes each source's time/RV/RV-error columns into BJD, RV (m/s),
    and RV error (m/s), correctly accounting for any BJD0 offset (e.g.
    "BJD-2400000") and unit (e.g. km/s). Every other original column is
    carried over as-is -- no attempt is made to match these across
    different data sets (e.g. one table's "FWHM" and another's "ccf_fwhm"),
    per the project's column-naming inconsistency across sources.
  - Median-subtracts the RV column within each (source table, instrument)
    group, to remove pipeline-to-pipeline systemic RV offsets that would
    otherwise choke a multi-instrument orbital fit. Grouping by instrument
    *within* a table matters because a single DACE download can combine
    many physically distinct instruments (e.g. CORAVEL ~-16500 m/s vs.
    HAMILTON ~0 m/s for the same star) -- subtracting one whole-table
    median would leave most of those instruments' offsets untouched.
  - Checks every VizieR table's times against the plausible range of real
    observation dates, and when the offset its header declares (e.g.
    "BJD-2450000") puts them outside that range, uses the standard offset
    (2400000, 2450000, MJD's 2400000.5) that brings them inside instead --
    a few VizieR tables mislabel their own offset. Noted as a warning.
  - Detects likely-duplicate RVs: same host, same instrument *family*
    (HARPS, HARPS03 and HARPS15 all match each other; an unnamed table's
    rows are assigned the family whose observations its timestamps
    coincide with -- see assign_match_families), timestamps from different
    source tables within DUPLICATE_WINDOW_SECONDS of each other
    (transitively grouped, not strict pairwise matching). Exactly one
    row per such group is kept -- chosen per a configurable default-source
    policy (see load_config) -- and every other row in the group is
    dropped, so the output has exactly one row per observation.
  - Writes aggregated_rv_tables/<host>_rvs_aggregated.csv.

Source type (VizieR vs. DACE) and column metadata are read directly back
out of the commented header download.py already writes at the top of each
file -- no need to re-query VizieR/DACE.

Usage (after `pip install -e .`):
    rv-aggregate-rvs
    rv-aggregate-rvs --host "tau Cet"
    rv-aggregate-rvs --init-config local   # write a starter rv_aggregate_config.json here
"""
import argparse
import json
import re
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from .ads_search import RV_INSTRUMENTS
from .download import sanitize

# Wide enough to absorb a real, bounded, named systematic: some pipelines
# report BJD on the UTC timescale, others on the modern TDB/TT standard
# (Eastman et al. 2010) -- the gap between them is exactly the current
# leap-second offset, TT - UTC = (TAI - UTC) + 32.184s, which has been
# 69.184s since the last leap second (2017) and was 67.184s as far back as
# 2012. Confirmed against a real pair: Kepler-10's HARPS-N exposure from
# 2013-07-08 differs by 67.64s between Dumusque et al. 2014's VizieR BJD
# and DACE's own recomputed BJD for the identical exposure -- matching the
# 2013-era TT-UTC offset (67.184s) to within barycentric-correction
# rounding. Not a generic "be more lenient" number: it's sized to this
# specific, well-documented effect, plus headroom.
DUPLICATE_WINDOW_SECONDS = 90.0

DEFAULT_CONFIG = {
    # "prefer_source": always pick the row whose source_type is earliest in
    # preferred_source_order (ties within the same source_type broken by
    # the more recent publication year, then alphabetically). "most_recent":
    # pick the row with the latest `year` outright (parsed from its
    # bibcode, falling back to retrieval date), regardless of source_type.
    "duplicate_default": "prefer_source",
    "preferred_source_order": ["vizier", "dace"],
}

LOCAL_CONFIG_NAME = "rv_aggregate_config.json"
GLOBAL_CONFIG_PATH = Path.home() / ".config" / "rv_search_and_download" / "config.json"

# Lines download.py writes look like "#   <name> [<unit>] - <description>"
# (vizier) or "#   <name> - <description>" (dace) -- always 3+ spaces after
# "#", which distinguishes them from single-space-indented narrative lines
# like "# Host: ..." or "# Retrieved via ... on ...".
COLUMN_LINE_RE = re.compile(r'^#\s{2,}(\S+)\s*(?:\[([^\]]*)\])?\s*-\s*(.*)$')
SOURCE_LINE_RE = re.compile(r'^# Source: (\S+)')
ADS_LINE_RE = re.compile(r'^# ADS: https://ui\.adsabs\.harvard\.edu/abs/(.+)/abstract$')
RETRIEVED_RE = re.compile(r'on (\d{4})-\d{2}-\d{2}$')
BIBCODE_IN_PARENS_RE = re.compile(r'\((\d{4}\S*)\)')

TIME_NAME_RE = re.compile(r'^(b?h?m?jd|time|rjd)$', re.IGNORECASE)
TIME_DESC_RE = re.compile(r'\b(b?h?m?jd|julian date)\b', re.IGNORECASE)
# The offset may be written with thousands separators, e.g. "BJD-2,400,000.0"
# (J/AJ/170/154) -- a plain \d+ stops at the first comma and silently
# reads no offset at all.
OFFSET_RE = re.compile(r'[bhm]?jd\s*[-\u2212]\s*(\d{1,3}(?:[,\s]\d{3})+|\d+)(\.\d+)?', re.IGNORECASE)
MJD_DESC_RE = re.compile(r'\bmjd\b|modified julian', re.IGNORECASE)

# Real RV observation times are after 1900-01-01 (JD 2415020.5) and not
# more than a year in the future. A table whose declared offset puts its
# times outside this range has a mislabeled offset (e.g. J/A+A/654/A104
# says "BJD-2450000" but its values are BJD-2400000, which would date its
# HARPS RVs to the 2140s).
PLAUSIBLE_JD_MIN = 2415020.5
CANDIDATE_TIME_OFFSETS = (2400000.0, 2450000.0, 0.0)

RV_NAME_RE = re.compile(r'^rv$|radial.?vel', re.IGNORECASE)
RV_ERR_NAME_RE = re.compile(r'^e_?rv$|rv_?err', re.IGNORECASE)
RV_DESC_RE = re.compile(r'radial veloc', re.IGNORECASE)
ERROR_DESC_RE = re.compile(r'uncertain|error|sigma', re.IGNORECASE)

# Some VizieR RV tables -- unlike the typical title-only case
# detect_vizier_instrument() handles -- do carry a per-row column naming
# which telescope/instrument took each RV, either as literal text (e.g. a
# "Tel" column with values like "HET") or as a numeric code explained right
# in the column's own description (e.g. "Instr [-] - [1,2] Instrument (1:
# ELODIE, 2: CORALIE)"). Recognizing these gives duplicate detection a real
# per-row instrument instead of one fallback label for the whole table.
INSTRUMENT_COLUMN_NAME_RE = re.compile(r'^(tel|telescope|inst|instr|instrument|spectro|spectrograph|facility)$', re.IGNORECASE)
INSTRUMENT_LEGEND_RE = re.compile(r'\((?:\s*\d+\s*:\s*[^,()]+,?\s*)+\)')
LEGEND_CODE_PAIR_RE = re.compile(r'(\d+)\s*:\s*([^,()]+)')

# A handful of VizieR tables identify the *telescope* rather than the
# instrument/spectrograph that took each RV (e.g. Wittenmyer et al. 2009's
# "Tel" column lists "HET", the Hobby-Eberly Telescope -- whose only RV
# spectrograph at the time was HRS). Mapped here so those rows still get a
# real, cross-source-matchable instrument name instead of the bare
# telescope label.
TELESCOPE_TO_INSTRUMENT = {
    "HET": "HRS",
}

# A handful of VizieR tables' per-row instrument-code column has its legend
# documented only in the catalog's external CDS ReadMe footnote ("Note (1):
# ..."), not inline in the column's own description the way
# parse_instrument_legend expects (e.g. Rosenthal et al. 2021's CLS table6
# just says "Inst [-] - Instrument code (1)"). Hardcoded per known table id
# (download.py's sanitized table_id, i.e. the downloaded file's stem) since
# there's nothing in the saved file's header to parse this from generically.
KNOWN_INSTRUMENT_CODE_LEGENDS = {
    # https://cdsarc.cds.unistra.fr/ftp/J/ApJS/255/8/ReadMe, Note (1) under
    # table6.dat. Codes cross-checked against DACE's own labels for the same
    # underlying CPS/HIRES program (folder names "HIRES_pre2004"/
    # "HIRES_post2004") by confirming overlapping timestamps between this
    # table's "j" rows and DACE's "HIRES-POST04" rows for the same host.
    "J_ApJS_255_8_table6": {"k": "HIRES-PRE04", "j": "HIRES-POST04", "apf": "APF", "lick": "HAMILTON"},
}

# DACE's own instrument-name spelling occasionally differs from the
# canonical RV_INSTRUMENTS name detect_vizier_instrument's title-keyword
# fallback returns (e.g. DACE's bare "HARPN" vs. everyone else's hyphenated
# "HARPS-N") -- without normalizing this, the same physical instrument's
# rows from VizieR and DACE never land in the same `instrument` group and
# so can never be flagged as possible duplicates, no matter how close their
# timestamps are. Deliberately just a spelling fix, not a version merge:
# DACE's versioned HARPS labels (HARPS03/HARPS15, before/after its 2015
# fiber upgrade) are left alone since those *are* meaningfully different
# instruments for RV zero-point purposes.
DACE_INSTRUMENT_ALIASES = {
    "HARPN": "HARPS-N",
}

# A specific DACE-internal data quirk: every row DACE tags with this
# publication bibcode (Dumusque et al. 2014's original HARPS-N RVs of
# Kepler-10) carries an "rjd" exactly 50000 too large under the documented
# "JD - 2400000" convention. Confirmed, not guessed: after subtracting
# 50000, both the fractional day *and* the RV value of each of these rows
# exactly match the independent VizieR mirror of the same dataset
# (J/ApJ/789/154/table1) to measurement precision, while DACE's *other*
# (untagged) HARPS-N rows for the same host use the documented offset
# correctly -- so this is isolated to this one bibcode's ingestion, not a
# general rjd bug.
DACE_BIBCODE_RJD_CORRECTIONS = {
    "2014ApJ...789..154D": -50000.0,
}


def parse_instrument_legend(desc):
    """Parse a column description like '[1,2] Instrument (1: ELODIE, 2:
    CORALIE)' into {'1': 'ELODIE', '2': 'CORALIE'}, or None if the
    description isn't an instrument/telescope code legend."""
    if not re.search(r'instrument|spectrograph|telescope', desc, re.IGNORECASE):
        return None
    m = INSTRUMENT_LEGEND_RE.search(desc)
    if not m:
        return None
    pairs = LEGEND_CODE_PAIR_RE.findall(m.group(0))
    return {code: label.strip() for code, label in pairs} if pairs else None


def find_instrument_row_source(columns):
    """Look for a per-row column identifying which telescope/instrument
    took each RV. Returns (column_name, legend_or_None), or (None, None)
    if no such column is named in the table's header metadata."""
    for name, info in columns.items():
        if INSTRUMENT_COLUMN_NAME_RE.match(name):
            return name, parse_instrument_legend(info["desc"])
    return None, None


def normalize_instrument_label(raw):
    raw = str(raw).strip()
    if raw in TELESCOPE_TO_INSTRUMENT:
        return TELESCOPE_TO_INSTRUMENT[raw]
    for inst in RV_INSTRUMENTS:
        if raw.lower() == inst.lower():
            return inst
    return raw


def load_config(start_dir=".", auto_create=True):
    """Load duplicate-resolution settings: a local rv_aggregate_config.json
    in `start_dir` takes priority, then a global config under
    ~/.config/rv_search_and_download/, then the built-in defaults.

    If neither config file exists and `auto_create` is True, a local
    rv_aggregate_config.json is written with the active (built-in default)
    settings -- so the duplicate-resolution policy is always a visible,
    editable file rather than a value buried in this module's source,
    matching what `--init-config` does on request.
    """
    local_path = Path(start_dir) / LOCAL_CONFIG_NAME
    if local_path.exists():
        return {**DEFAULT_CONFIG, **json.loads(local_path.read_text())}, str(local_path)
    if GLOBAL_CONFIG_PATH.exists():
        return {**DEFAULT_CONFIG, **json.loads(GLOBAL_CONFIG_PATH.read_text())}, str(GLOBAL_CONFIG_PATH)
    if auto_create:
        path = write_starter_config("local", start_dir)
        print(f"No duplicate-resolution config found -- wrote one with the default settings to {path}. "
              "Edit this file to change which source is preferred, or delete it to go back to the built-in defaults.")
        return dict(DEFAULT_CONFIG), str(path)
    return dict(DEFAULT_CONFIG), "built-in defaults"


def write_starter_config(scope, start_dir="."):
    path = Path(start_dir) / LOCAL_CONFIG_NAME if scope == "local" else GLOBAL_CONFIG_PATH
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(DEFAULT_CONFIG, indent=2) + "\n")
    return path


def parse_header(path):
    """Return the leading '#'-commented lines of a downloaded RV table."""
    comments = []
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            comments.append(line.rstrip("\n"))
    return comments


def parse_column_metadata(comments):
    columns = {}
    for line in comments:
        m = COLUMN_LINE_RE.match(line)
        if m:
            name, unit, desc = m.groups()
            columns[name] = {"unit": (unit or "").strip(), "desc": desc.strip()}
    return columns


def detect_source_type(comments):
    for line in comments:
        m = SOURCE_LINE_RE.match(line)
        if m:
            return "dace" if m.group(1).upper() == "DACE" else "vizier"
    return None


def extract_bibcode(comments, source_type):
    if source_type == "vizier":
        for line in comments:
            m = ADS_LINE_RE.match(line)
            if m:
                return m.group(1)
    elif source_type == "dace":
        for line in comments:
            if line.startswith("# Triggered by:"):
                m = BIBCODE_IN_PARENS_RE.search(line)
                if m:
                    return m.group(1)
    return None


def extract_retrieved_year(comments):
    for line in comments:
        m = RETRIEVED_RE.search(line)
        if m:
            return int(m.group(1))
    return None


def extract_table_title(comments):
    """The VizieR table's own title (e.g. "HARPS-N RV measurements"), if
    download.py wrote one -- often names the instrument even when the
    table's column names/descriptions and sanitized id don't (see
    detect_vizier_instrument)."""
    for line in comments:
        if line.startswith("# Table title:"):
            return line[len("# Table title:"):].strip()
    return None


def parse_time_offset(desc, column_name=""):
    """Offset a time column's description declares (e.g. "BJD-2400000",
    "BJD-2,400,000.0"); 2400000.5 for an MJD column with no explicit
    number; else 0."""
    m = OFFSET_RE.search(desc)
    if m:
        return float(re.sub(r'[,\s]', '', m.group(1)) + (m.group(2) or ""))
    if MJD_DESC_RE.search(desc) or column_name.lower() == "mjd":
        return 2400000.5
    return 0.0


def plausible_jd_max():
    return pd.Timestamp(date.today()).to_julian_date() + 366.0


def resolve_time_offset(values, declared_offset, mjd_like=False):
    """Return (offset, warning_or_None). Keeps the declared offset when it
    puts every time inside [PLAUSIBLE_JD_MIN, today + 1 yr]; otherwise uses
    the one standard offset that does (MJD's 2400000.5 first if the column
    looks like MJD). If none or several do, keeps the declared offset and
    says so."""
    v = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    if v.empty:
        return declared_offset, None
    lo, hi = v.min(), v.max()
    jd_max = plausible_jd_max()

    def ok(off):
        return PLAUSIBLE_JD_MIN <= lo + off and hi + off <= jd_max

    if ok(declared_offset):
        return declared_offset, None
    candidates = ((2400000.5,) if mjd_like else ()) + CANDIDATE_TIME_OFFSETS
    good = [c for c in dict.fromkeys(candidates) if ok(c)]
    if len(good) >= 1 and (mjd_like and good[0] == 2400000.5 or len(good) == 1):
        return good[0], (f"declared time offset {declared_offset:g} puts times at JD {lo + declared_offset:.1f}"
                         f"-{hi + declared_offset:.1f}, outside the plausible range; used offset {good[0]:g} instead")
    return declared_offset, (f"time values {lo:g}-{hi:g} are implausible with the declared offset "
                             f"{declared_offset:g} and no single standard offset fixes them -- left as declared")


def find_time_column(columns):
    for name, info in columns.items():
        if TIME_NAME_RE.match(name) or TIME_DESC_RE.search(info["desc"]):
            return name, parse_time_offset(info["desc"], name)
    return None, None


def find_rv_columns(columns):
    rv_col, err_col = None, None
    for name, info in columns.items():
        is_rv_like = RV_NAME_RE.search(name) or RV_DESC_RE.search(info["desc"])
        if not is_rv_like:
            continue
        is_error = RV_ERR_NAME_RE.search(name) or ERROR_DESC_RE.search(info["desc"])
        if is_error and err_col is None:
            err_col = name
        elif not is_error and rv_col is None:
            rv_col = name
    return rv_col, err_col


def unit_to_mps_factor(unit):
    u = (unit or "").strip().lower().replace(" ", "")
    if u in ("km/s", "kms-1", "kms^-1"):
        return 1000.0
    return 1.0


def detect_vizier_instrument(columns, table_id, table_title=None):
    """Best-effort instrument label for a VizieR table, which usually has
    no per-row instrument column. Falls back to a stable per-table
    pseudo-label when no known RV instrument name shows up in the table's
    own column names/descriptions/title -- duplicate detection then simply
    won't match this table's rows against another source's, which is the
    correct (conservative) behavior when the instrument truly can't be
    determined.
    """
    haystack = table_id + " " + (table_title or "") + " " + " ".join(f"{n} {i['desc']}" for n, i in columns.items())
    found = {i for i in RV_INSTRUMENTS if re.search(rf'\b{re.escape(i)}\b', haystack, re.IGNORECASE)}
    # Drop a match that's purely a substring of another, longer match found
    # in the same haystack (e.g. "HARPS" inside "HARPS-N") -- otherwise an
    # unambiguous single-instrument table gets wrongly treated as ambiguous.
    found = sorted(i for i in found if not any(i != j and i.upper() in j.upper() for j in found))
    return found[0] if len(found) == 1 else f"table:{table_id}"


def decimal_text_precision(raw_value):
    """Granularity implied by how many decimal digits a time value's
    *original written text* has, e.g. "50682.00000" -> 5 decimals (a
    genuinely precise, if numerically round, value). Deliberately reads
    the raw CSV text, not a parsed float's repr: float repr silently drops
    trailing zeros, which would make a precise-but-round value look far
    coarser than it was actually published with (50682.00000 parses to
    the float 50682.0, repr'd back as just "50682.0" -- 1 decimal, not 5)."""
    s = str(raw_value).strip()
    if not s or "e" in s.lower() or "." not in s:
        return 0.0
    return 10.0 ** (-len(s.split(".")[1]))


def load_vizier_table(path, columns, table_title=None):
    time_col, offset = find_time_column(columns)
    rv_col, err_col = find_rv_columns(columns)
    df = pd.read_csv(path, comment="#")
    if not time_col or not rv_col or time_col not in df.columns or rv_col not in df.columns:
        return None, "could not identify time/RV columns from this table's header metadata"

    instr_col, legend = find_instrument_row_source(columns)
    legend = legend or KNOWN_INSTRUMENT_CODE_LEGENDS.get(path.stem)
    if instr_col and instr_col in df.columns:
        raw = df[instr_col].astype(str).str.strip()
        if legend:
            raw = raw.map(lambda v: legend.get(v, v))
        instrument = raw.map(normalize_instrument_label)
    else:
        instrument = detect_vizier_instrument(columns, path.stem, table_title)

    raw_time = pd.read_csv(path, comment="#", usecols=[time_col], dtype=str)[time_col]
    mjd_like = bool(MJD_DESC_RE.search(columns[time_col]["desc"])) or time_col.lower() == "mjd"
    offset, note = resolve_time_offset(df[time_col], offset, mjd_like=mjd_like)
    out = pd.DataFrame({
        "time_bjd": df[time_col].astype(float) + offset,
        "time_precision_days": raw_time.map(decimal_text_precision),
        "rv_raw_mps": df[rv_col].astype(float) * unit_to_mps_factor(columns[rv_col]["unit"]),
        "rv_err_mps": (df[err_col].astype(float) * unit_to_mps_factor(columns[err_col]["unit"])
                       if err_col and err_col in df.columns else float("nan")),
        "instrument": instrument,
    })
    extras = df.drop(columns=[c for c in (time_col, rv_col, err_col) if c], errors="ignore")
    return pd.concat([out, extras.reset_index(drop=True)], axis=1), note


def load_dace_table(path):
    df = pd.read_csv(path, comment="#")
    missing = {"rjd", "rv", "rv_err"} - set(df.columns)
    if missing:
        return None, f"missing expected DACE column(s): {sorted(missing)}"
    raw_rjd = pd.read_csv(path, comment="#", usecols=["rjd"], dtype=str)["rjd"]

    # DACE keeps every reprocessing of an observation under successive
    # pipeline (DRS) versions, not just the current one -- an outdated
    # reduction is effectively a same-table duplicate of its own latest
    # reduction (same timestamp/instrument) that the cross-table duplicate
    # detection below would never catch, since it only compares rows from
    # *different* source tables. Drop anything not flagged as the latest
    # reduction before that detection ever runs.
    if "is_latest_drs" in df.columns:
        keep = df["is_latest_drs"] != False  # noqa: E712 (NaN must stay, only drop literal False)
        df = df[keep].reset_index(drop=True)
        raw_rjd = raw_rjd[keep].reset_index(drop=True)

    rjd = df["rjd"].astype(float)
    if "pub_bibcode" in df.columns:
        rjd = rjd + df["pub_bibcode"].map(DACE_BIBCODE_RJD_CORRECTIONS).fillna(0.0)

    out = pd.DataFrame({
        "time_bjd": rjd + 2400000.0,
        "time_precision_days": raw_rjd.map(decimal_text_precision),
        "rv_raw_mps": df["rv"].astype(float),
        "rv_err_mps": df["rv_err"].astype(float),
        "instrument": (df["instrument_name"].map(lambda v: DACE_INSTRUMENT_ALIASES.get(str(v), v))
                       if "instrument_name" in df.columns else "unknown"),
        "source_bibcode": df["pub_bibcode"] if "pub_bibcode" in df.columns else None,
    })
    drop = [c for c in ("rjd", "rv", "rv_err", "instrument_name", "pub_bibcode") if c in df.columns]
    extras = df.drop(columns=drop)
    return pd.concat([out, extras.reset_index(drop=True)], axis=1), None


def load_source_file(path):
    """Return (standardized DataFrame, warning) for one downloaded RV
    table. If df is None, warning explains why the file was skipped;
    otherwise warning is None or a non-fatal note (e.g. a time offset that
    was corrected)."""
    comments = parse_header(path)
    source_type = detect_source_type(comments)
    bibcode = extract_bibcode(comments, source_type)
    fallback_year = extract_retrieved_year(comments)

    if source_type == "dace":
        df, warning = load_dace_table(path)
    elif source_type == "vizier":
        df, warning = load_vizier_table(path, parse_column_metadata(comments), extract_table_title(comments))
    else:
        return None, "no recognized '# Source:' header (not produced by this pipeline's download stage?)"
    if df is None:
        return None, warning

    if "source_bibcode" not in df.columns:
        df["source_bibcode"] = bibcode
    elif bibcode is not None:
        # Only fill in the header's fallback bibcode when there is one --
        # passing fillna(None) itself (as opposed to just never calling it)
        # raises ValueError on some pandas versions ("Must specify a fill
        # 'value' or 'method'"), which is exactly what happens for a DACE
        # table with no resolved provenance reference (its "Triggered by:"
        # line is the generic "queried directly" text, not a bibcode) and
        # rows whose own pub_bibcode is missing -- there's nothing to fall
        # back to, so those rows' source_bibcode should just stay NaN.
        df["source_bibcode"] = df["source_bibcode"].fillna(bibcode)
    df["source_table"] = path.name
    df["source_type"] = source_type
    df["_fallback_year"] = fallback_year
    return df, warning  # warning here is a non-fatal note (e.g. a corrected time offset), or None


# Abbreviations some tables use for an instrument, as label prefixes
# (after upper-casing and dropping punctuation): "CARM_VIS" is CARMENES,
# DACE's "HARPN" is HARPS-N.
FAMILY_PREFIX_ALIASES = {"CARM": "CARMENES", "HARPN": "HARPS-N"}


def instrument_family(label):
    """The RV_INSTRUMENTS name a label belongs to, ignoring case,
    punctuation and version/era suffixes: "HARPS03", "HARPS15" and "HARPS"
    are all HARPS; "ESPRESSO19" and "ESPRESSOpre" are ESPRESSO;
    "HIRES-POST04" is HIRES; "HARPS-N"/"HARPSN" is HARPS-N (the longest
    matching name wins). None for a label naming no known instrument
    (e.g. a VizieR pseudo-label "table:...", or "Pre"/"Post").

    Used only to decide which rows can be duplicates of each other; the
    output keeps each row's own `instrument` label, so versioned labels
    (HARPS03 vs HARPS15) still get separate RV zero points downstream.
    """
    s = re.sub(r"[^A-Z0-9]", "", str(label).upper())
    best, best_len = None, 0
    prefixes = [(re.sub(r"[^A-Z0-9]", "", i.upper()), i) for i in RV_INSTRUMENTS] + list(FAMILY_PREFIX_ALIASES.items())
    for key, inst in prefixes:
        if s.startswith(key) and len(key) > best_len:
            best, best_len = inst, len(key)
    return best


# Spectrographs with more than one simultaneous channel (CARMENES VIS/NIR,
# MAROON-X red/blue) produce one RV per arm for the *same* exposure: same
# instrument, same timestamp, but independent measurements, never
# duplicates. The arm is read from the row's label or its source table's
# name (e.g. "CARM_VIS", "MAROON-X_r1", "..._rv_nir.csv").
ARM_RE = re.compile(r'(?:^|[^A-Za-z])(vis|nir|red|blue|[rb](?=\d))(?:$|[^A-Za-z])', re.IGNORECASE)
ARM_NAMES = {"vis": "VIS", "nir": "NIR", "red": "RED", "r": "RED", "blue": "BLUE", "b": "BLUE"}


def instrument_arm(label, source_table=""):
    """'VIS', 'NIR', 'RED' or 'BLUE' if the label (or, failing that, the
    source table's file name) names a spectrograph arm; else None."""
    for text in (str(label), Path(str(source_table)).stem):
        m = ARM_RE.search(text)
        if m:
            return ARM_NAMES[m.group(1).lower()]
    return None


def assign_match_families(df, window_seconds=DUPLICATE_WINDOW_SECONDS, min_fraction=0.5):
    """Series aligned to df.index: the key each row is matched under in
    find_duplicate_groups -- its instrument family plus, for multi-arm
    spectrographs, the arm ("CARMENES/VIS"), so simultaneous VIS and NIR
    RVs of one exposure are never taken for duplicates.

    Rows whose label names a known instrument get instrument_family(label).
    A (source_table, label) group whose label names none -- a VizieR table
    titled without an instrument ("table:J_A_A_602_A88_tablea1"), or
    labelled only "Pre"/"Post" -- is assigned the key of the rows in
    *another* source table whose timestamps its own coincide with (within
    the duplicate window) for at least `min_fraction` of its rows: a table
    of unnamed provenance whose epochs are one instrument's epochs is that
    instrument's data. Known families are tried first, then other unnamed
    groups (two papers' tables of the same unnamed data). Otherwise it
    keeps a key of its own label, so it only matches rows carrying that
    same label (the previous behavior).
    """
    window_days = window_seconds / 86400.0
    # object dtype keeps None as None (a default Series turns it into NaN)
    fam = pd.Series([instrument_family(l) for l in df["instrument"]], index=df.index, dtype=object)
    arm = pd.Series([instrument_arm(l, t) for l, t in zip(df["instrument"], df["source_table"])],
                    index=df.index, dtype=object)
    key = pd.Series([("label:" + str(l)) if f is None else (f if a is None else f"{f}/{a}")
                     for f, a, l in zip(fam, arm, df["instrument"])], index=df.index, dtype=object)

    def coincident(times, ref):
        ref = np.sort(ref)
        pos = np.clip(np.searchsorted(ref, times), 0, len(ref) - 1)
        prev = np.clip(pos - 1, 0, len(ref) - 1)
        nearest = np.minimum(np.abs(ref[pos] - times), np.abs(ref[prev] - times))
        return int((nearest <= window_days).sum())

    unnamed = sorted(df[fam.isna()].groupby(["source_table", "instrument"]).groups.items(),
                     key=lambda kv: -len(kv[1]))
    for (table, _label), idx in unnamed:
        times = df.loc[idx, "time_bjd"].to_numpy(dtype=float)
        own_arm = instrument_arm(_label, table)
        others = df[(df["source_table"] != table) & (key != key.loc[idx[0]])]
        if own_arm is not None:  # an arm-tagged table only matches that arm (or arm-less data)
            others = others[[a in (None, own_arm) for a in arm.loc[others.index]]]
        best, best_n = None, 0
        for known_first in (True, False):
            pool = others[fam.loc[others.index].notna() == known_first]
            for k, kidx in pool.groupby(key.loc[pool.index]).groups.items():
                n = coincident(times, pool.loc[kidx, "time_bjd"].to_numpy(dtype=float))
                if n > best_n:
                    best, best_n = k, n
            if best is not None and best_n >= min_fraction * len(times):
                break
        if best is not None and best_n >= min_fraction * len(times):
            key.loc[idx] = best
    return key


def find_duplicate_groups(df, window_seconds=DUPLICATE_WINDOW_SECONDS):
    """Greedy, constrained union-find over rows sharing an instrument
    family (the `instrument_match` column if present -- see
    assign_match_families -- else `instrument`), sorted by time: candidate pairs within the matching tolerance of each
    other are merged into the same group, closest-in-time first, *except*
    a merge is refused whenever it would put two rows sharing the same
    (source_table, source_bibcode) key into one group -- two rows from the
    very same table and publication are a real, intentional pair of
    observations from that pipeline, never a duplicate of each other, no
    matter how they'd otherwise get chained together transitively through
    a third row from a different source. (A transitive chain matters: a
    coarsely-timed third row can sit within tolerance of two *other* rows
    that are themselves genuinely distinct observations sharing one
    pipeline -- naive transitive linking would wrongly merge those two
    together. Processing merges in increasing time-gap order and refusing
    any that would violate the one-row-per-key invariant avoids that.)

    Rows from a different table, or from the same DACE download but
    tagged with a different publication bibcode (DACE keeps
    re-submitted/reprocessed historical data under its new paper's
    bibcode without removing the original paper's own copy), are eligible
    to merge.

    The matching tolerance is `window_seconds`, widened per-pair to half
    the coarser of the two rows' own apparent timestamp rounding (the
    `time_precision_days` column set by load_vizier_table/load_dace_table
    from each row's *original written text* -- not the parsed time_bjd
    float, whose repr silently drops trailing zeros and would make a
    precise-but-round value look far coarser than it really was) -- so a
    coarsely-rounded source isn't compared against a precise one using a
    tolerance sized for the precise side.

    Returns a Series aligned to df.index: an integer group id for rows
    with at least one match, NA otherwise.
    """
    window_days = window_seconds / 86400.0
    n = len(df)
    parent = list(range(n))

    def table_bibcode_key(i):
        # A missing bibcode must compare equal to another missing bibcode
        # (NaN != NaN in a plain tuple comparison would otherwise treat
        # every pair of same-table, no-bibcode rows as "different sources"
        # and wrongly link any two of them that just happen to be close in
        # time, e.g. consecutive exposures of the same star).
        bibcode = df.at[i, "source_bibcode"]
        return df.at[i, "source_table"], bibcode if pd.notna(bibcode) else None

    keys_by_root = {i: {table_bibcode_key(i)} for i in range(n)}

    def find(i):
        root = i
        while parent[root] != root:
            root = parent[root]
        while parent[i] != root:
            parent[i], i = root, parent[i]
        return root

    def try_union(i, j):
        """Merge i's and j's groups unless that would put two same-keyed
        rows in one group; returns whether the merge happened."""
        ri, rj = find(i), find(j)
        if ri == rj:
            return False
        if keys_by_root[ri] & keys_by_root[rj]:
            return False
        parent[ri] = rj
        keys_by_root[rj] |= keys_by_root.pop(ri)
        return True

    precision = df["time_precision_days"] if "time_precision_days" in df.columns else pd.Series(0.0, index=df.index)
    tol = (precision.fillna(0.0) / 2).clip(lower=window_days)
    # DACE times are mid-exposure; a paper's own table may give another
    # point of the same exposure (L 98-59: J/AJ/170/154 HARPS times sit
    # 380-410 s from DACE's for 900 s exposures). Where a DACE row's
    # exposure time is known, it may match anything within half its
    # exposure plus the usual window -- still shorter than the spacing of
    # two back-to-back exposures, so distinct observations are not merged.
    if "texp" in df.columns and "source_type" in df.columns:
        texp = pd.to_numeric(df["texp"], errors="coerce").where(df["source_type"] == "dace")
        tol = pd.concat([tol, (texp / 2 / 86400.0 + window_days).fillna(0.0)], axis=1).max(axis=1)

    match_col = "instrument_match" if "instrument_match" in df.columns else "instrument"
    for _, idx in df.groupby(match_col).groups.items():
        order = sorted(idx, key=lambda i: df.at[i, "time_bjd"])
        # A safe (possibly loose) upper bound to scan to -- the actual
        # merge below still applies the precise per-pair tolerance, so
        # scanning a few extra candidates here costs time, not correctness.
        max_tol = tol.loc[order].max() if len(order) else window_days

        candidates = []
        for a in range(len(order)):
            i = order[a]
            b = a + 1
            while b < len(order) and df.at[order[b], "time_bjd"] - df.at[i, "time_bjd"] <= max_tol:
                j = order[b]
                dt = df.at[j, "time_bjd"] - df.at[i, "time_bjd"]
                pair_tol = max(tol.at[i], tol.at[j])
                if dt <= pair_tol and table_bibcode_key(i) != table_bibcode_key(j):
                    candidates.append((dt, i, j))
                b += 1

        # Closest-in-time pairs claim a group first, so a genuine
        # duplicate pair is merged before a more-distant, coarser-timed
        # row gets the chance to bridge two unrelated same-pipeline rows
        # together (see try_union).
        for _, i, j in sorted(candidates, key=lambda c: c[0]):
            try_union(i, j)

    roots = pd.Series([find(i) for i in range(n)], index=df.index)
    counts = roots.value_counts()
    is_dup = roots.map(counts) > 1
    uniq = sorted(roots[is_dup].unique())
    relabel = {g: i + 1 for i, g in enumerate(uniq)}
    return roots.where(is_dup).map(relabel)


def choose_preferred(df, group_id, config):
    order = config.get("preferred_source_order", DEFAULT_CONFIG["preferred_source_order"])
    rank = {name: i for i, name in enumerate(order)}
    strategy = config.get("duplicate_default", DEFAULT_CONFIG["duplicate_default"])

    is_preferred = pd.Series(True, index=df.index)
    for _, idx in df.groupby(group_id, dropna=True).groups.items():
        idx = list(idx)
        if strategy == "most_recent":
            best = max(idx, key=lambda i: (
                df.at[i, "year"] if pd.notna(df.at[i, "year"]) else -1,
                -rank.get(df.at[i, "source_type"], len(order)),
            ))
        else:
            # Within the same preferred source_type (e.g. two different
            # VizieR tables covering the same observation), prefer the more
            # recent publication year before falling back to alphabetical
            # source_table as a last-resort tiebreak.
            best = min(idx, key=lambda i: (
                rank.get(df.at[i, "source_type"], len(order)),
                -(df.at[i, "year"] if pd.notna(df.at[i, "year"]) else -1),
                df.at[i, "source_table"],
            ))
        for i in idx:
            is_preferred.at[i] = (i == best)
    return is_preferred


FRONT_COLUMNS = [
    "host", "time_bjd", "rv_mps", "rv_err_mps", "rv_raw_mps", "rv_median_subtracted_mps",
    "instrument", "instrument_match", "source_table", "source_type", "source_bibcode", "year",
    "duplicate_group",
]


def aggregate_host(host_dir, hostname, config, window_seconds=DUPLICATE_WINDOW_SECONDS):
    """Combine every downloaded RV table for one host into a single
    analysis-ready DataFrame, dropping every non-preferred row of each
    detected duplicate group (see choose_preferred) so the output contains
    exactly one row per observation. Returns (DataFrame or None, warnings,
    source_files, n_dropped) -- n_dropped is the number of rows removed as
    duplicates (0 if df is None)."""
    files = sorted(p for p in host_dir.glob("*.csv") if not p.name.endswith("_rvs_aggregated.csv"))
    frames, warnings, used = [], [], []
    for path in files:
        df, warning = load_source_file(path)
        if warning:
            warnings.append(f"{path.name}: {warning}")
        if df is None:
            continue
        df = df.dropna(subset=["time_bjd", "rv_raw_mps"])
        if len(df) == 0:
            warnings.append(f"{path.name}: no usable rows after parsing")
            continue
        frames.append(df)
        used.append(path.name)
    if not frames:
        return None, warnings, used, 0

    combined = pd.concat(frames, ignore_index=True, sort=False)

    group_key = combined["source_table"].astype(str) + "::" + combined["instrument"].astype(str)
    medians = combined.groupby(group_key)["rv_raw_mps"].median()
    combined["rv_median_subtracted_mps"] = group_key.map(medians)
    combined["rv_mps"] = combined["rv_raw_mps"] - combined["rv_median_subtracted_mps"]

    combined["year"] = pd.to_numeric(combined["source_bibcode"].astype(str).str.slice(0, 4), errors="coerce")
    combined["year"] = combined["year"].fillna(combined["_fallback_year"])
    combined = combined.drop(columns=["_fallback_year"])

    combined["instrument_match"] = assign_match_families(combined, window_seconds=window_seconds)
    combined["duplicate_group"] = find_duplicate_groups(combined, window_seconds=window_seconds)
    is_preferred = choose_preferred(combined, combined["duplicate_group"], config)
    n_dropped = int((~is_preferred).sum())
    combined = combined[is_preferred].reset_index(drop=True)
    combined = combined.drop(columns=["time_precision_days"])  # internal to find_duplicate_groups only

    combined.insert(0, "host", hostname)
    combined = combined.sort_values("time_bjd").reset_index(drop=True)
    extra_cols = [c for c in combined.columns if c not in FRONT_COLUMNS]
    combined = combined[FRONT_COLUMNS + extra_cols]
    return combined, warnings, used, n_dropped


COLUMN_DOCS = [
    ("time_bjd", "d", "Barycentric (or similar) Julian Date, BJD0 offset restored"),
    ("rv_mps", "m/s", "Radial velocity, analysis-ready: median-subtracted per (source_table, instrument)"),
    ("rv_err_mps", "m/s", "Radial velocity uncertainty"),
    ("rv_raw_mps", "m/s", "Radial velocity before median subtraction"),
    ("rv_median_subtracted_mps", "m/s", "Per (source_table, instrument) median subtracted from rv_raw_mps"),
    ("instrument", "-", "Spectrograph/instrument name (best-effort 'table:<id>' fallback if undetermined)"),
    ("instrument_match", "-", "Instrument family used to match duplicates across sources (see assign_match_families)"),
    ("source_table", "-", "Downloaded file this row came from (under downloaded_rv_tables/<host>/)"),
    ("source_type", "-", "vizier or dace"),
    ("source_bibcode", "-", "ADS bibcode for this row's source/publication, if known"),
    ("year", "-", "Publication/retrieval year used for the 'most_recent' duplicate policy"),
    ("duplicate_group", "-", "Shared id for rows that had at least one other likely-duplicate observation from a "
                             "different source table, dropped in favor of this one per the duplicate-resolution "
                             "policy below (blank = no duplicate found)"),
]


def write_aggregated(out_path, hostname, df, config, config_source, used_files, warnings, n_dropped=0):
    lines = [
        f"# Host: {hostname}",
        f"# Aggregated from {len(used_files)} source table(s): {', '.join(used_files)}",
        f"# Generated by rv_search_and_download.aggregate on {date.today().isoformat()}",
        f"# Duplicate-detection window: {DUPLICATE_WINDOW_SECONDS}s; "
        f"policy: {config.get('duplicate_default')} "
        f"(preferred_source_order={config.get('preferred_source_order')}) -- from {config_source}",
        f"# {n_dropped} duplicate row(s) from other source tables dropped (see duplicate_group below for "
        "which kept rows had one).",
    ]
    for w in warnings:
        # A warning about a file that was still used is a note (e.g. a
        # corrected time offset), not a skip.
        used = w.split(": ", 1)[0] in set(used_files)
        lines.append(f"# NOTE: {w}" if used else f"# WARNING: skipped {w}")
    lines.append("# Columns:")
    for name, unit, desc in COLUMN_DOCS:
        lines.append(f"#   {name} [{unit}] - {desc}")
    lines.append("# All other columns are carried over verbatim from each source table and are NOT matched across tables.")

    with open(out_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    df.to_csv(out_path, mode="a", index=False)


def aggregate_all(downloaded_dir="downloaded_rv_tables", out_dir="aggregated_rv_tables",
                   host=None, config_dir=".", window_seconds=DUPLICATE_WINDOW_SECONDS, verbose=False):
    """Aggregate every host (or a comma-separated subset via `host`) that
    has at least one downloaded RV table. Returns {hostname: out_path}."""
    downloaded_dir = Path(downloaded_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    config, config_source = load_config(config_dir)
    print(f"Duplicate-resolution policy: {config.get('duplicate_default')} "
          f"(preferred_source_order={config.get('preferred_source_order')}) -- from {config_source}")

    # download.py names each folder sanitize(hostname), which is lossy
    # ("Teegarden's Star" -> "Teegarden_s_Star"), so match the requested
    # hosts by their sanitized form and keep the caller's own spelling --
    # turning "_" back into spaces never matches a name with an apostrophe.
    wanted = {sanitize(h.strip()): h.strip() for h in host.split(",") if h.strip()} if host else None

    results = {}
    for host_dir in sorted(p for p in downloaded_dir.iterdir() if p.is_dir()):
        if wanted is not None:
            if host_dir.name not in wanted:
                continue
            hostname = wanted[host_dir.name]
        else:
            hostname = host_dir.name.replace("_", " ")
        print(hostname)
        df, warnings, used, n_dropped = aggregate_host(host_dir, hostname, config, window_seconds)
        for w in warnings:
            print(f"  ! {w}")
        if df is None:
            print("  ! no usable source tables -- skipping")
            continue
        out_path = out_dir / f"{sanitize(hostname)}_rvs_aggregated.csv"
        write_aggregated(out_path, hostname, df, config, config_source, used, warnings, n_dropped)
        print(f"  wrote {out_path} ({len(df)} rows from {len(used)} table(s), "
              f"{n_dropped} duplicate row(s) dropped)")
        results[hostname] = out_path

    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--downloaded-dir", default="downloaded_rv_tables")
    parser.add_argument("--out-dir", default="aggregated_rv_tables")
    parser.add_argument("--host", default=None,
                         help="One hostname, a comma-separated list, or omit to process every downloaded host")
    parser.add_argument("--config-dir", default=".", help="Directory to look for a local rv_aggregate_config.json in")
    parser.add_argument("--window-seconds", type=float, default=DUPLICATE_WINDOW_SECONDS,
                         help="Max timestamp difference to treat two RVs as possible duplicates")
    parser.add_argument("--init-config", choices=["local", "global"], default=None,
                         help="Write a starter rv_aggregate_config.json (local: current dir; global: ~/.config/rv_search_and_download/) and exit")
    args = parser.parse_args()

    if args.init_config:
        path = write_starter_config(args.init_config)
        print(f"Wrote starter config to {path}")
        return

    aggregate_all(
        downloaded_dir=args.downloaded_dir,
        out_dir=args.out_dir,
        host=args.host,
        config_dir=args.config_dir,
        window_seconds=args.window_seconds,
    )


if __name__ == "__main__":
    main()
