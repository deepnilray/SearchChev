"""DR4 search hits (12 Dec 2026): DR4 ids used as given, DR3 skipped without a DR3 id, SCoPe position match, verdict merge."""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import sources as S  # noqa: E402
import finalize_dr4hits as FZ  # noqa: E402


def test_dr4_map_uses_given_ids():
    stars = [dict(source_id=1, ra=0, dec=0, period_d=1, dr4_source_id=11), dict(source_id=2, ra=0, dec=0, period_d=1, dr4_source_id=22)]
    m = S.dr4_map(stars)
    assert m[1][0] == [11] and m[2][0] == [22]


def test_radii():
    assert S.CONE_ARCSEC == 10.0 and S.VSX_ARCSEC == 5.0


def test_dr3_not_queried_without_dr3_id():
    res = S.gaia_source("flag", "dr3")([dict(source_id=5, ra=0, dec=0, period_d=1, has_dr3=False)])
    assert res[5]["status"] == "OK" and res[5]["hits"] == []


def test_scope_position_match(tmp_path, monkeypatch):
    for b in S.SCOPE_BUNDLES:
        pd.DataFrame(dict(gaia_id=[99] if b == "01_00" else [], period=[0.5] if b == "01_00" else [],
                          vnv_xgb=[0.9] if b == "01_00" else [], vnv_dnn=[0.1] if b == "01_00" else [],
                          ra=[10.001] if b == "01_00" else [], dec=[20.0] if b == "01_00" else [],
                          class1=["e"] if b == "01_00" else [], p1=[0.9] if b == "01_00" else [])).to_parquet(tmp_path / f"idx_{b}.parquet")
    monkeypatch.setattr(S, "SCOPE_DIR", str(tmp_path))
    near = dict(source_id=7, ra=10.0, dec=20.0, period_d=0.5)            # 3.4 arcsec away, different id
    far = dict(source_id=8, ra=10.01, dec=20.0, period_d=0.5)            # 34 arcsec away
    r = S.scope_source([near, far])
    assert r[7]["hits"] and r[7]["hits"][0]["periods"] == [0.5]
    assert r[8]["hits"] == []


def test_worst():
    assert FZ.worst("NEW", "UNVERIFIED") == "UNVERIFIED"
    assert FZ.worst("KNOWN_PERIOD", "UNVERIFIED") == "KNOWN_PERIOD"
    assert FZ.worst("NEW_FLAG_ONLY", "KNOWN_OTHER_PERIOD") == "KNOWN_OTHER_PERIOD"
