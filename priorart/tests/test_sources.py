import pandas as pd
import pytest

import common as C
import sources as S
import verdict as V

SCHEMA_ROWS = [
    ("gaiadr4.vari_rotation_modulation", "source_id", ""), ("gaiadr4.vari_rotation_modulation", "best_rotation_period", "d"),
    ("gaiadr4.vari_rotation_modulation", "best_rotation_period_error", "d"), ("gaiadr4.vari_rotation_modulation", "best_rotation_period_fap", ""),
    ("gaiadr4.vari_rrlyrae", "source_id", ""), ("gaiadr4.vari_rrlyrae", "fund_freq1", "1 / d"),
    ("gaiadr4.vari_rrlyrae", "fund_freq1_error", "1 / d"), ("gaiadr4.vari_rrlyrae", "fund_freq1_harmonic_ampl_g", "mag"),
    ("gaiadr4.vari_short_timescale", "source_id", ""), ("gaiadr4.vari_short_timescale", "frequency", "1 / d"),
    ("gaiadr4.vari_yso", "source_id", ""), ("gaiadr4.vari_yso", "periodicity_index_g", ""),
    ("gaiadr4.vari_spurious_signals", "source_id", ""), ("gaiadr4.vari_spurious_signals", "gls_freq_g_fov", "1 / d"),
    ("gaiadr4.vari_noid", "frequency", "1 / d"),
    ("gaiadr4.vari_classifier_feature", "source_id", ""), ("gaiadr4.vari_classifier_feature", "ls_frequency", "1 / d"),
    ("gaiadr4.vari_classifier_feature", "ls_frequency_ls_power_bp", ""), ("gaiadr4.vari_classifier_feature", "ls_frequency_fap_log10_g_fov", ""),
]


def test_vari_columns_discovered_from_tap_schema(monkeypatch):
    monkeypatch.setattr(S, "tap", lambda url, q, **k: pd.DataFrame(SCHEMA_ROWS, columns=["table_name", "column_name", "unit"]))
    S._TAP_CACHE.clear()
    cols = S.vari_period_columns("u", "gaiadr4")
    assert cols["vari_rotation_modulation"] == [("best_rotation_period", "period")]
    assert cols["vari_rrlyrae"] == [("fund_freq1", "freq")]
    assert cols["vari_short_timescale"] == [("frequency", "freq")]
    assert cols["vari_classifier_feature"] == [("ls_frequency", "freq")]
    assert "vari_yso" not in cols and "vari_spurious_signals" not in cols and "vari_noid" not in cols
    S._TAP_CACHE.clear()


def test_gaia_vari_hits_convert_frequency_to_period(monkeypatch):
    S._TAP_CACHE[("u", "gaiadr4")] = {"vari_short_timescale": [("frequency", "freq")], "vari_rotation_modulation": [("best_rotation_period", "period")]}
    answers = {"vari_short_timescale": pd.DataFrame(dict(source_id=["10"], frequency=["4.0"])),
               "vari_rotation_modulation": pd.DataFrame(dict(source_id=["10"], best_rotation_period=[""]))}
    monkeypatch.setattr(S, "tapq", lambda url, q, bulk=None: next(v for k, v in answers.items() if k in q))
    out = S.gaia_vari_hits("u", "gaiadr4", [10], {10: 1})
    hs = {h["name"]: h for h in out[1]}
    assert hs["gaiadr4.vari_short_timescale (10)"]["periods"] == [0.25]
    assert hs["gaiadr4.vari_rotation_modulation (10)"]["periods"] == []        # in the table, no period value: flag only
    assert V.verdict(0.5, {"g": dict(status="OK", error="", hits=out[1])})["verdict"] == V.KNOWN_PERIOD
    S._TAP_CACHE.clear()


def test_dr4_flag_semantics(monkeypatch):
    d = pd.DataFrame(dict(source_id=["10", "11", "12", "13"], phot_variable_flag=["VARIABLE", "POSSIBLE", "NON_VARIABLE", ""],
                          phot_variable_best_class=["", "", "", ""], phot_variable_score=["0.99", "0.6", "0.1", ""]))
    monkeypatch.setattr(S, "tapq", lambda url, q, bulk=None: d)
    out = S.gaia_flag_hits("u", "gaiadr4", [10, 11, 12, 13], {10: 1, 11: 2, 12: 3, 13: 4}, "")
    assert set(out) == {1, 2}                                                  # NON_VARIABLE and empty are not flags


def test_bulk_prefix_naming():
    assert S.bulk_prefix("vari_classifier_feature") == "VariClassifierFeature"
    assert S.bulk_prefix("vari_rrlyrae") == "VariRrlyrae"
    assert S.bulk_prefix("vari_gvd_classifier_feature") == "VariGvdClassifierFeature"


CHEN = """#RESOURCE=x
ID\tPer\tPer-g\tPer-r\t_r
 \td\td\td\tarcsec
--\t---\t---\t---\t---
ZTFJ1\t0.25\t \t0.2501\t1.5
"""


def test_vizier_source_reads_units_from_header(monkeypatch):
    tabs = C.parse_vizier_tsv("#Coosys\n" + CHEN.replace("ID\tPer\tPer-g\tPer-r\t_r", "_r\tID\tPer\tPer-g\tPer-r").replace("ZTFJ1\t0.25\t \t0.2501\t1.5", "1.5\tZTFJ1\t0.25\t \t0.2501").replace(" \td\td\td\tarcsec", "arcsec\t \td\td\td"))
    monkeypatch.setattr(S, "vizier_cone", lambda *a, **k: tabs)
    r = S.make_vizier_source("ZTF_Chen2020")([dict(source_id=1, ra=1.0, dec=2.0, period_d=0.5)])
    h = r[1]["hits"][0]
    assert h["name"] == "ZTFJ1" and h["sep"] == 1.5 and h["periods"] == [0.25, 0.2501]
    assert V.verdict(0.5, {"c": r[1]})["verdict"] == V.KNOWN_PERIOD


def test_vizier_error_is_error_not_empty(monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("no VizieR mirror answered")
    monkeypatch.setattr(S, "vizier_cone", boom)
    r = S.make_vizier_source("ASASSN")([dict(source_id=1, ra=1.0, dec=2.0, period_d=0.5)])
    assert r[1]["status"] == "ERROR"
    assert V.verdict(0.5, {"c": r[1]})["verdict"] == V.UNVERIFIED


def test_flag_only_catalogues_never_give_periods(monkeypatch):
    tabs = C.parse_vizier_tsv("#Coosys\n_r\tOID\tPvar\narcsec\t \t \n--\t--\t--\n0.5\tX\t0.9\n")
    monkeypatch.setattr(S, "vizier_cone", lambda *a, **k: tabs)
    r = S.make_vizier_source("ZTF_ML_Arevalo2026")([dict(source_id=1, ra=1.0, dec=2.0, period_d=0.9)])
    assert r[1]["hits"][0]["periods"] == [] and V.verdict(0.9, {"c": r[1]})["verdict"] == V.NEW


def test_registry_has_required_sources():
    keys = {s.key for s in S.registry()}
    need = {"gaia_dr3_flag", "gaia_dr3_vari", "gaia_dr4_flag", "gaia_dr4_vari", "vsx_live", "simbad", "alerce", "zvar", "scope",
            "vanroestel", "snad", "viz_all_index", "viz_ASASSN", "viz_ATLAS_Heinze2018", "viz_ZTF_Chen2020", "viz_CRTS_Drake2014",
            "viz_WISE_Chen2018", "viz_TESS_EB_Prsa", "viz_Kepler_EB_Prsa2011", "viz_K2_Armstrong2016", "viz_NSVS_Hoffman2009",
            "viz_SuperWASP_Thiemann2021", "viz_RitterKolb"}
    assert need <= keys
    assert len(keys) == len(S.registry())
    assert sum(k.startswith("viz_") and k != "viz_all_index" for k in keys) >= 17          # the 17 curated catalogues of curated_check.py


def test_vizier_index_decodes_plus_signs(monkeypatch):
    html = ("VizieR <a href='/viz-bin/VizieR?-source=J/A%2BA/708/A384'>Milky Way halo RR Lyrae</a> "
            "<a href='/viz-bin/VizieR?-source=II/313'>PTF catalog</a> -source=")

    class R:
        text = html
    monkeypatch.setattr(S, "http", lambda *a, **k: R())
    assert S.vizier_index(1.0, 2.0) == {"J/A+A/708/A384": "Milky Way halo RR Lyrae", "II/313": "PTF catalog"}


def test_classifier_feature_frequencies_count_only_when_they_match(monkeypatch):
    S._TAP_CACHE[("u", "gaiadr4")] = {"vari_classifier_feature": [("ls_frequency", "freq")]}
    monkeypatch.setattr(S, "bulk_lookup", lambda t, c, ids: pd.DataFrame(dict(source_id=["10"], ls_frequency=["3.0"])))
    out = S.gaia_vari_hits("u", "gaiadr4", [10], {10: 1})
    res = {"g": dict(status="OK", error="", hits=out[1])}
    assert V.verdict(0.9, res)["verdict"] == V.NEW                  # 1/3 d does not match 0.9 d: listed, not 'other period'
    assert V.verdict(1 / 3, res)["verdict"] == V.KNOWN_PERIOD
    S._TAP_CACHE.clear()
