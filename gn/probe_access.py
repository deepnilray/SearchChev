"""Read-only probe: which anonymous route can page through gaiadr4.vari_unsupervised? Prints timings and row counts only."""
import time
from astroquery.gaia import Gaia
Gaia.ROW_LIMIT = -1
J = ("FROM gaiadr4.vari_unsupervised AS u LEFT OUTER JOIN gaiadr4.vari_classifier_result AS c ON c.source_id = u.source_id ")
S = "SELECT TOP 50000 u.source_id, u.model_name, u.latent_coordinates, c.classifier_best_class_name AS cls "
tests = [("esa_window_join", S + J + "WHERE u.source_id BETWEEN 4000000000000000000 AND 4001000000000000000"),
         ("esa_window_nojoin", "SELECT TOP 50000 source_id, model_name FROM gaiadr4.vari_unsupervised WHERE source_id BETWEEN 4000000000000000000 AND 4001000000000000000"),
         ("esa_orderby_nojoin", "SELECT TOP 5000 source_id FROM gaiadr4.vari_unsupervised WHERE source_id > 4000000000000000000 ORDER BY source_id"),
         ("esa_orderby_join", S.replace("50000", "5000") + J + "WHERE u.source_id > 4000000000000000000 ORDER BY u.source_id")]
try:
    import pyvo
    svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
    names = [t.name for t in svc.tables]
    print("ari tables", len(names), [n for n in names if "vari" in n.lower() or "class" in n.lower()][:40], flush=True)
    try:
        print("ari maxrec", svc.maxrec, "hardlimit", svc.hardlimit, flush=True)
    except Exception as e:
        print("ari limits ERR", repr(e)[:120], flush=True)
    tab = next((n for n in names if n.lower().endswith("vari_unsupervised")), None)
    if tab:
        t0 = time.time()
        r = svc.run_async(f"SELECT TOP 200000 source_id, model_name, latent_coordinates FROM {tab} WHERE source_id BETWEEN 4000000000000000000 AND 4050000000000000000", maxrec=200000).to_table()
        print("ari window", tab, "rows", len(r), round(time.time() - t0, 1), "s", "latent type", type(r["latent_coordinates"][0]).__name__, flush=True)
except Exception as e:
    print("ari ERR", repr(e)[:300], flush=True)

for name, q in tests:
    t0 = time.time()
    try:
        r = Gaia.launch_job_async(q).get_results(); print(name, "rows", len(r), round(time.time() - t0, 1), "s", flush=True)
    except Exception as e:
        print(name, "ERR", repr(e)[:200], round(time.time() - t0, 1), "s", flush=True)
