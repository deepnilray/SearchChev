import math

import pandas as pd
import pytest

import common as C
import run_check as RC
import verdict as V

TSV = """#
#RESOURCE=yCat_1
#Name: J/X/1
#Table\tJ_X_1_t1:
#Column\t_r\t(F9.3)\tDistance
_r\tName\tPer\te_Per\tPorb\tRAJ2000
arcsec\t \td\td\t \tdeg
---------\t----\t---\t---\t----\t------
1.234\tstarA\t0.5000\t0.001\t7.5\t10.0
4.9\tstarB\t \t \t \t10.1

#RESOURCE=yCat_2
#Table\tJ_X_1_t2:
_r\tID\tf
arcsec\t \tc/d
-----\t--\t-
2.000\tz\t4.0
"""


def test_parse_two_tables():
    t = C.parse_vizier_tsv(TSV)
    assert len(t) == 2
    assert t[0]["columns"] == ["_r", "Name", "Per", "e_Per", "Porb", "RAJ2000"]
    assert t[0]["units"][2] == "d" and len(t[0]["rows"]) == 2
    assert t[1]["rows"][0]["f"] == "4.0"


def test_empty_response_has_no_tables():
    assert C.parse_vizier_tsv("#\n#Coosys\tJ2000\n") == []


def test_response_ok():
    assert C.vizier_response_ok("#Coosys\tJ2000:\teq_FK5\n#RESOURCE=x")
    assert not C.vizier_response_ok("#Coosys\n#INFO\tError=Table or Catalog not found: J/X/1")
    assert not C.vizier_response_ok("<html>overloaded</html>")


def test_value_to_days_units():
    assert C.value_to_days("0.5", "d", "period") == [0.5]
    assert C.value_to_days("12", "h", "period") == [0.5]
    assert C.value_to_days("720", "min", "period") == [0.5]
    assert C.value_to_days("43200", "s", "period") == [0.5]
    assert C.value_to_days("2", "d-1", "freq") == [0.5]
    assert C.value_to_days("2", "1 / d", "freq") == [0.5]
    assert C.value_to_days("2", "d**-1", "freq") == [0.5]
    assert C.value_to_days("2", "c/d", "freq") == [0.5]
    assert C.value_to_days("", "d", "period") == []
    assert C.value_to_days("0", "d", "period") == []


def test_unknown_unit_is_never_guessed():
    with pytest.raises(ValueError):
        C.value_to_days("0.5", "", "period")
    with pytest.raises(ValueError):
        C.value_to_days("0.5", "mag", "period")


def test_array_columns():
    assert C.value_to_days("{0.1,0.25}", "1 / d", "freq") == pytest.approx([10.0, 4.0])


def test_extract_periods_fixed_columns():
    t = C.parse_vizier_tsv(TSV)[0]
    p, bad, note = C.extract_periods(t, t["rows"][0], [("Per", "period")])
    assert p == [0.5] and not bad
    p, bad, note = C.extract_periods(t, t["rows"][1], [("Per", "period")])
    assert p == [] and not bad                      # blank cell: flag-only entry
    p, bad, note = C.extract_periods(t, t["rows"][0], [("Nope", "period")])
    assert bad and "missing" in note               # a changed schema must not look like 'no period'


def test_generic_columns_need_units():
    t = C.parse_vizier_tsv(TSV)[0]
    g = C.generic_period_columns(t["columns"], t["units"])
    assert ("Per", "period") in g and ("Porb", "unparsed") in g and all(c != "e_Per" for c, _ in g)
    p, bad, note = C.extract_periods(t, t["rows"][0], g)
    assert p == [0.5] and bad                       # Porb has a value but no unit: flagged for a human


def test_sep_arcsec():
    assert C.sep_arcsec(10, 20, 10, 20) == 0
    assert C.sep_arcsec(10, 0, 10, 1 / 3600) == pytest.approx(1.0, rel=1e-6)
    assert C.sep_arcsec(0, 0, 180, 0) == pytest.approx(180 * 3600)


def test_build_output_columns_and_verdicts():
    D = pd.DataFrame(dict(source_id=[1, 2, 3], ra=[1.0, 2.0, 3.0], dec=[0.0, 0.0, 0.0], period_d=[0.5, 0.5, 0.5], extra=["a", "b", "c"]))
    good = lambda hits: dict(status="OK", error="", hits=hits, raw=None)
    h = lambda p, n="cat": dict(name=n, periods=p, sep=2.0, needs_match=False, note="", period_unparsed=False)
    res = {"s1": {1: good([h([0.5])]), 2: good([]), 3: good([])},
           "s2": {1: good([]), 2: good([h([], "V* flag")]), 3: dict(status="ERROR", error="down", hits=[], raw=None)}}
    O = RC.build_output(D, None, res)
    assert O.verdict.tolist() == ["KNOWN_PERIOD", "NEW", "UNVERIFIED"]
    assert O.extra.tolist() == ["a", "b", "c"]                      # input columns carried through
    for k in ("s1", "s2"):
        for suf in ("hit", "name", "period_d", "sep_arcsec"):
            assert f"{k}__{suf}" in O
    assert O["s2__hit"].tolist() == ["0", "1", "ERROR"]
    assert O["s1__period_d"][0] == "0.5" and O["s1__sep_arcsec"][0] == "2.0"
    assert O.flag_only_entries[1] == "s2:V* flag" and O.failed_sources[2] == "s2"
    assert D.source_id.tolist() == [1, 2, 3]                        # input frame untouched


def test_scope_reader(tmp_path, monkeypatch):
    import sources as S
    for b in S.SCOPE_BUNDLES:
        rows = [] if b != "01_00" else [dict(gaia_id=7, period=0.5, field=1, filter=1, vnv_xgb=0.9, vnv_dnn=0.1, class1="ew", p1=0.8, class2="ea", p2=0.1),
                                       dict(gaia_id=8, period=3.0, field=1, filter=1, vnv_xgb=0.2, vnv_dnn=0.1, class1="ew", p1=0.8, class2="ea", p2=0.1)]
        pd.DataFrame(rows, columns=["gaia_id", "period", "field", "filter", "vnv_xgb", "vnv_dnn", "class1", "p1", "class2", "p2"]).astype(
            {"gaia_id": "int64"}).to_parquet(tmp_path / f"idx_{b}.parquet")
    monkeypatch.setattr(S, "SCOPE_DIR", str(tmp_path))
    st = [dict(source_id=7, ra=0, dec=0, period_d=0.5), dict(source_id=8, ra=0, dec=0, period_d=0.5), dict(source_id=9, ra=0, dec=0, period_d=0.5)]
    r = S.scope_source(st)
    assert V.verdict(0.5, {"scope": r[7]})["verdict"] == V.KNOWN_PERIOD
    assert V.verdict(0.5, {"scope": r[8]})["verdict"] == V.NEW          # present below vnv 0.5: listed, not a period
    assert r[8]["hits"] and V.verdict(0.5, {"scope": r[9]})["verdict"] == V.NEW and not r[9]["hits"]
    (tmp_path / "idx_05_04.parquet").unlink()
    r = S.scope_source(st)
    assert all(x["status"] == "ERROR" for x in r.values())             # an incomplete SCoPe sweep is never 'no hit'
    assert V.verdict(0.5, {"scope": r[9]})["verdict"] == V.UNVERIFIED


def test_vsx_period_and_distance(monkeypatch):
    import sources as S

    class Resp:
        def json(self):
            return {"VSXObjects": {"VSXObject": [
                {"Name": "A", "RA2000": "10.0", "Declination2000": "20.0", "Period": "0.5", "VariabilityType": "EW"},
                {"Name": "B", "RA2000": "10.0", "Declination2000": "20.002", "Period": "", "VariabilityType": "EA"}]}}
    monkeypatch.setattr(S, "http", lambda *a, **k: Resp())
    hits, _ = S.vsx_fn(dict(source_id=1, ra=10.0, dec=20.0, period_d=0.5))
    assert hits[0]["periods"] == [0.5] and not hits[0]["needs_match"]
    assert hits[1]["needs_match"] and hits[1]["sep"] == pytest.approx(7.2, abs=0.05)
    assert V.verdict(0.5, {"vsx": dict(status="OK", error="", hits=hits[1:])})["verdict"] == V.NEW


def test_collector(tmp_path):
    import collect_dr4search as CD
    txt = "source_id,verdict,ra,dec,period,G,auto_grade\n708336868430804224,PASS,125.8,29.4,6.45,16.3,A\n1,FAIL,1,1,1,1,A\n"
    d = CD.pass_rows(txt, "x/dossier.csv")
    assert d.source_id.tolist() == [708336868430804224]                  # exact 19-digit id, not float-rounded
    old = pd.DataFrame(dict(source_id=[5], ra=[1.0], dec=[1.0], period_d=[2.0]))
    m = CD.merge(old, d)
    assert m.source_id.tolist() == [5, 708336868430804224]
    assert CD.merge(m, d).source_id.tolist() == [5, 708336868430804224]


def test_collector_reads_branch_from_a_subdirectory(tmp_path):
    import subprocess
    import collect_dr4search as CD
    run = lambda *a: subprocess.run(a, cwd=tmp_path, check=True, capture_output=True)
    run("git", "init", "-q", "-b", "res")
    (tmp_path / "shards" / "s0").mkdir(parents=True)
    (tmp_path / "shards" / "s0" / "dossier.csv").write_text(
        "source_id,verdict,ra,dec,period\n708336868430804224,PASS,125.8,29.4,6.45\n2,FAIL,1,1,1\n")
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "x.txt").write_text("x")
    run("git", "add", "-A")
    run("git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "x")
    found = list(CD.from_git("res", cwd=str(tmp_path / "sub")))
    assert [f for f, _ in found] == ["shards/s0/dossier.csv"]
    assert CD.pass_rows(found[0][1], found[0][0]).source_id.tolist() == [708336868430804224]
