import pytest
import verdict as V


def hit(periods=(), **kw):
    return dict(name=kw.pop("name", "x"), periods=list(periods), sep=kw.pop("sep", 1.0), needs_match=kw.pop("needs_match", False),
                note="", period_unparsed=kw.pop("unparsed", False))


def ok(*hits):
    return dict(status="OK", error="", hits=list(hits))


ERR = dict(status="ERROR", error="boom", hits=[])
OURS = 0.5


# ---- period matching
@pytest.mark.parametrize("p,expect", [
    (0.5, True), (0.5 * 1.02, True), (0.5 * 0.98, True), (0.5 * 1.0201, False), (0.5 * 0.9799, False),   # +-2% at x1
    (0.25, True), (0.25 * 1.02, True), (0.25 * 1.03, False),                                              # 0.5x
    (1.0, True), (1.0 * 0.98, True), (1.0 * 1.03, False),                                                 # 2x
    (0.75, False), (0.3333, False), (2.0, False), (0.1, False)])
def test_period_matches(p, expect):
    assert V.period_matches(p, OURS) is expect


@pytest.mark.parametrize("p", [None, 0, -1, float("nan"), float("inf"), "abc"])
def test_period_matches_rejects_bad_values(p):
    assert V.period_matches(p, OURS) is False
    assert V.period_matches(OURS, p) is False


def test_other_harmonics_do_not_match():
    for k in (1 / 3, 2 / 3, 3, 4):
        assert not V.period_matches(OURS * k, OURS)


# ---- verdicts
def test_new_when_every_source_answers_with_nothing():
    r = V.verdict(OURS, {"a": ok(), "b": ok()})
    assert r["verdict"] == V.NEW and r["errors"] == []


def test_new_lists_flag_only_entries():
    r = V.verdict(OURS, {"gaia_dr3_flag": ok(hit(name="VARIABLE")), "b": ok()})
    assert r["verdict"] == V.NEW and r["flags"] == ["gaia_dr3_flag:VARIABLE"]
    r = V.verdict(OURS, {"simbad": ok(hit(name="V* foo")), "b": ok()})   # a SIMBAD variable entry is NEW_FLAG_ONLY (Dec 2026)
    assert r["verdict"] == V.NEW_FLAG_ONLY and r["flags"] == ["simbad:V* foo"]


def test_known_period():
    for p in (0.5, 0.25, 1.0, 0.505):
        assert V.verdict(OURS, {"a": ok(hit([p]))})["verdict"] == V.KNOWN_PERIOD


def test_known_other_period():
    r = V.verdict(OURS, {"a": ok(hit([0.77]))})
    assert r["verdict"] == V.KNOWN_OTHER_PERIOD and r["other"] == ["a:x"]


def test_unparsed_period_needs_a_human():
    assert V.verdict(OURS, {"a": ok(hit([], unparsed=True))})["verdict"] == V.KNOWN_OTHER_PERIOD


def test_one_match_among_several_periods_is_known_period():
    assert V.verdict(OURS, {"a": ok(hit([0.77, 3.3, 1.0]))})["verdict"] == V.KNOWN_PERIOD


def test_match_beats_other_period_in_another_source():
    r = V.verdict(OURS, {"a": ok(hit([0.77])), "b": ok(hit([0.5]))})
    assert r["verdict"] == V.KNOWN_PERIOD and r["other"] == ["a:x"] and r["matched"] == ["b:x"]


def test_failed_source_makes_unverified_never_new():
    r = V.verdict(OURS, {"a": ok(), "b": ERR})
    assert r["verdict"] == V.UNVERIFIED and r["errors"] == ["b"]


def test_failed_source_with_flag_only_is_still_unverified():
    assert V.verdict(OURS, {"a": ok(hit(name="V*")), "b": ERR})["verdict"] == V.UNVERIFIED


def test_known_survives_a_failed_source():
    assert V.verdict(OURS, {"a": ok(hit([0.5])), "b": ERR})["verdict"] == V.KNOWN_PERIOD
    assert V.verdict(OURS, {"a": ok(hit([0.9])), "b": ERR})["verdict"] == V.KNOWN_OTHER_PERIOD


def test_far_entry_counts_only_with_matching_period():
    far_bad = hit([0.9], needs_match=True, sep=20)
    far_ok = hit([0.5], needs_match=True, sep=20)
    far_flag = hit([], needs_match=True, sep=20)
    assert V.verdict(OURS, {"vsx": ok(far_bad)})["verdict"] == V.NEW
    assert V.verdict(OURS, {"vsx": ok(far_flag)})["verdict"] == V.NEW
    assert V.verdict(OURS, {"vsx": ok(far_ok)})["verdict"] == V.KNOWN_PERIOD


def test_no_sources_is_new_only_because_nothing_failed():
    assert V.verdict(OURS, {})["verdict"] == V.NEW


def test_tolerance_is_parameter():
    assert V.verdict(OURS, {"a": ok(hit([0.52]))}, tol=0.05)["verdict"] == V.KNOWN_PERIOD
    assert V.verdict(OURS, {"a": ok(hit([0.52]))}, tol=0.01)["verdict"] == V.KNOWN_OTHER_PERIOD


# ---- NEW_FLAG_ONLY and vsx_known
@pytest.mark.parametrize("src", ["vsx_live", "viz_VSX_vizier", "simbad", "alerce", "snad", "SIMBAD", "ALeRCE"])
def test_flag_in_named_source_gives_new_flag_only(src):
    r = V.verdict(OURS, {src: ok(hit(name="V* foo")), "b": ok()})
    assert r["verdict"] == V.NEW_FLAG_ONLY and r["variability_flags"] == [f"{src}:V* foo"]


@pytest.mark.parametrize("src", ["gaia_dr3_flag", "gaia_dr4_flag", "viz_GaiaDR2_LAV_Mowlavi2021", "viz_all_index", "zvar"])
def test_flag_in_other_source_stays_new(src):
    r = V.verdict(OURS, {src: ok(hit(name="x")), "b": ok()})
    assert r["verdict"] == V.NEW and r["variability_flags"] == []


def test_new_flag_only_ranks_below_unverified_and_known():
    assert V.verdict(OURS, {"simbad": ok(hit(name="V*")), "b": ERR})["verdict"] == V.UNVERIFIED
    assert V.verdict(OURS, {"simbad": ok(hit(name="V*")), "a": ok(hit([0.5]))})["verdict"] == V.KNOWN_PERIOD
    assert V.verdict(OURS, {"simbad": ok(hit(name="V*")), "a": ok(hit([0.9]))})["verdict"] == V.KNOWN_OTHER_PERIOD


def test_far_vsx_flag_does_not_make_flag_only():
    far_flag = hit([], needs_match=True, sep=20)
    r = V.verdict(OURS, {"vsx_live": ok(far_flag)})
    assert r["verdict"] == V.NEW and r["vsx_known"] is False


@pytest.mark.parametrize("sep,known", [(0.0, True), (4.99, True), (5.0, True), (5.01, False), (None, False), (float("nan"), False)])
def test_vsx_known_within_5_arcsec(sep, known):
    for src in ("vsx_live", "viz_VSX_vizier"):
        assert V.verdict(OURS, {src: ok(hit([0.9], sep=sep))})["vsx_known"] is known


def test_vsx_known_whatever_the_period_or_verdict():
    r = V.verdict(OURS, {"vsx_live": ok(hit([0.5], sep=1.0))})
    assert r["verdict"] == V.KNOWN_PERIOD and r["vsx_known"] is True
    r = V.verdict(OURS, {"vsx_live": ok(hit([], sep=3.0)), "x": ERR})
    assert r["verdict"] == V.UNVERIFIED and r["vsx_known"] is True


def test_non_vsx_close_entry_is_not_vsx_known():
    assert V.verdict(OURS, {"simbad": ok(hit(name="V*", sep=0.5))})["vsx_known"] is False
