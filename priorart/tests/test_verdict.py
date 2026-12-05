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
    r = V.verdict(OURS, {"simbad": ok(hit(name="V* foo")), "b": ok()})
    assert r["verdict"] == V.NEW and r["flags"] == ["simbad:V* foo"]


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
