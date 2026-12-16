"""Tests for stage 4 (aggregate.py): time offsets, cross-label duplicate
matching, multi-arm spectrographs, and host-name selection."""
import pandas as pd
import pytest

from rv_search_and_download import aggregate as A


# --- time offsets -----------------------------------------------------------
@pytest.mark.parametrize("desc, name, expected", [
    ("Time of the measurement, UTC (BJD-2400000)", "Time", 2400000.0),
    ("[58408/58931] Reduced Barycentric Julian date, BJD-2,400,000.0", "JD", 2400000.0),
    ("Barycentric Julian Date of observation (BJD-2450000)", "BJD", 2450000.0),
    ("Barycentric Julian date", "BJD", 0.0),
    ("Modified Julian Date", "MJD", 2400000.5),
])
def test_parse_time_offset(desc, name, expected):
    assert A.parse_time_offset(desc, name) == expected


def test_declared_offset_kept_when_plausible():
    off, note = A.resolve_time_offset([58408.8, 58931.2], 2400000.0)
    assert off == 2400000.0 and note is None


def test_mislabelled_offset_corrected():
    # J/A+A/654/A104: says BJD-2450000, values are BJD-2400000
    off, note = A.resolve_time_offset([52999.7, 57994.9], 2450000.0)
    assert off == 2400000.0
    assert "used offset" in note


def test_full_jd_needs_no_offset():
    off, note = A.resolve_time_offset([2458408.8, 2458931.2], 0.0)
    assert off == 0.0 and note is None


# --- instrument families and arms --------------------------------------------
@pytest.mark.parametrize("label, family", [
    ("HARPS03", "HARPS"), ("HARPS15", "HARPS"), ("HARPS", "HARPS"),
    ("HARPS-N", "HARPS-N"), ("HARPN", "HARPS-N"),
    ("ESPRESSO19", "ESPRESSO"), ("ESPRESSOpre", "ESPRESSO"),
    ("HIRES-POST04", "HIRES"), ("CARM_VIS", "CARMENES"),
    ("Pre", None), ("table:J_A_A_602_A88_tablea1", None), ("CORAVEL", None),
])
def test_instrument_family(label, family):
    assert A.instrument_family(label) == family


@pytest.mark.parametrize("label, table, arm", [
    ("CARM_VIS", "x.csv", "VIS"),
    ("CARMENES", "J_A_A_627_A49_rv_nir.csv", "NIR"),
    ("MAROON-X_r1", "", "RED"),
    ("MAROON-X_b2", "", "BLUE"),
    ("HARPS15", "dace.csv", None),
    ("table:J_A_A_602_A88_tablea1", "J_A_A_602_A88_tablea1.csv", None),
])
def test_instrument_arm(label, table, arm):
    assert A.instrument_arm(label, table) == arm


def _rows(times, instrument, table, bibcode="2020X", source_type="vizier", **extra):
    return pd.DataFrame({"time_bjd": times, "instrument": instrument, "source_table": table,
                         "source_bibcode": bibcode, "source_type": source_type,
                         "time_precision_days": 1e-5, **extra})


T = [2458000.1, 2458001.1, 2458002.1, 2458003.1]


def test_versioned_labels_match_across_sources():
    df = pd.concat([_rows(T, "HARPS", "paper.csv"),
                    _rows([t + 60 / 86400 for t in T], "HARPS03", "dace.csv", bibcode=None)], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    assert A.find_duplicate_groups(df).notna().all()


def test_unnamed_table_inherits_coincident_family():
    df = pd.concat([_rows(T, "table:J_X_tablea1", "J_X_tablea1.csv"),
                    _rows(T, "HARPS03", "dace.csv", bibcode=None),
                    _rows([t + 0.3 for t in T], "CORALIE14", "dace.csv", bibcode=None)], ignore_index=True)
    key = A.assign_match_families(df)
    assert set(key[df["source_table"] == "J_X_tablea1.csv"]) == {"HARPS"}


def test_two_unnamed_tables_of_same_data_match():
    df = pd.concat([_rows(T, "table:J_X_tablee1", "J_X_tablee1.csv"),
                    _rows(T, "table:J_X_tablee2", "J_X_tablee2.csv")], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    assert A.find_duplicate_groups(df).notna().all()


def test_unrelated_unnamed_table_keeps_own_label():
    df = pd.concat([_rows(T, "table:J_X_tablea1", "J_X_tablea1.csv"),
                    _rows([t + 0.4 for t in T], "HARPS03", "dace.csv", bibcode=None)], ignore_index=True)
    key = A.assign_match_families(df)
    assert set(key[df["source_table"] == "J_X_tablea1.csv"]) == {"label:table:J_X_tablea1"}


def test_simultaneous_vis_and_nir_are_not_duplicates():
    # Teegarden's Star: a 2019 NIR table and a 2024 table's VIS rows of the same exposures
    df = pd.concat([_rows(T, "CARMENES", "J_A_A_627_A49_rv_nir.csv"),
                    _rows(T, "CARM_VIS", "J_A_A_684_A117_tablea1.csv", bibcode="2024X")], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    assert A.find_duplicate_groups(df).isna().all()


def test_same_arm_in_two_papers_is_duplicate():
    df = pd.concat([_rows(T, "table:J_A_A_627_A49_rv_vis", "J_A_A_627_A49_rv_vis.csv"),
                    _rows(T, "CARM_VIS", "J_A_A_684_A117_tablea1.csv", bibcode="2024X"),
                    _rows(T, "CARMENES", "J_A_A_627_A49_rv_nir.csv")], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    groups = A.find_duplicate_groups(df)
    assert groups[df["source_table"] != "J_A_A_627_A49_rv_nir.csv"].notna().all()
    assert groups[df["source_table"] == "J_A_A_627_A49_rv_nir.csv"].isna().all()


def test_dace_exposure_time_widens_window():
    # L 98-59: paper times ~400 s from DACE mid-exposure times, 900 s exposures
    paper = _rows(T, "HARPS", "paper.csv")
    dace = _rows([t + 400 / 86400 for t in T], "HARPS15", "dace.csv", bibcode=None, source_type="dace", texp=900.0)
    df = pd.concat([paper, dace], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    assert A.find_duplicate_groups(df).notna().all()
    df = pd.concat([paper, dace.assign(texp=float("nan"))], ignore_index=True)
    df["instrument_match"] = A.assign_match_families(df)
    assert A.find_duplicate_groups(df).isna().all()


# --- host selection ----------------------------------------------------------
VIZIER_FILE = """# Host: Teegarden's Star
# Source: VizieR catalog J/X/1 (table J/X/1/rv)
# Columns:
#   BJD [d] - Barycentric Julian date
#   RV [m / s] - Radial velocity
#   e_RV [m / s] - Radial velocity error
BJD,RV,e_RV
2458000.1,1.0,0.5
2458001.1,2.0,0.5
"""


def test_host_with_apostrophe_is_aggregated(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    host_dir = tmp_path / "downloaded_rv_tables" / "Teegarden_s_Star"
    host_dir.mkdir(parents=True)
    (host_dir / "J_X_1_rv.csv").write_text(VIZIER_FILE)
    out = A.aggregate_all(tmp_path / "downloaded_rv_tables", tmp_path / "agg", host="Teegarden's Star",
                          config_dir=tmp_path)
    assert list(out) == ["Teegarden's Star"]
    assert out["Teegarden's Star"].exists()


def test_corrected_offset_is_noted_not_skipped(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    host_dir = tmp_path / "downloaded_rv_tables" / "HD_39194"
    host_dir.mkdir(parents=True)
    (host_dir / "J_A_A_654_A104_hd39194.csv").write_text(
        VIZIER_FILE.replace("Barycentric Julian date", "Barycentric Julian Date (BJD-2450000)")
                   .replace("2458000.1", "52999.7").replace("2458001.1", "53002.7"))
    out = A.aggregate_all(tmp_path / "downloaded_rv_tables", tmp_path / "agg", host="HD 39194",
                          config_dir=tmp_path)
    text = out["HD 39194"].read_text()
    assert "# NOTE: J_A_A_654_A104_hd39194.csv: declared time offset" in text
    assert "skipped" not in text
    df = pd.read_csv(out["HD 39194"], comment="#")
    assert df["time_bjd"].round(1).tolist() == [2452999.7, 2453002.7]
