"""Fresh stars for the second detector: nothing scored in round one is reused."""
import csv
import targets_build as tb
used={r["gaia_id"] for n in("ctrl_wd","ctrl_wdm","pos","search","templates") for r in csv.DictReader(open(f"lists/{n}.csv"))}
cap={}
real=tb.write
tb.write=lambda name,rows: cap.__setitem__(name,rows)
tb.build_ctrl_wdm(190); tb.build_ctrl_wd(190); tb.build_pos(200)
for src,dst,n in(("ctrl_wd","fresh_wd",90),("ctrl_wdm","fresh_wdm",90),("pos","fresh_pos",60)):
    rows=[r for r in cap[src] if r["gaia_id"] not in used and float(r["ra"])==float(r["ra"])]
    ids=set(); rows=[r for r in rows if not(r["gaia_id"] in ids or ids.add(r["gaia_id"]))]
    real(dst,rows[:n])
