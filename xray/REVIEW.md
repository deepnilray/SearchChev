# Independent code review (errors only)

## 2026-12-11, review of xray-run.yml / xray-final.yml / s3_lc.py changes
| # | Finding | Status |
|---|---|---|
| 2 | xray-final deleted the only plaintext raw-candidate copy even when the job failed | FIXED: deleted only on success (`|| true` if already gone) |
| 3 | zvar/in_xray.csv did not exist, and could come from another xray-run | FIXED: xray-final builds it from the same raw candidates it checks (as s3b_raw.py does) and runs the ZVAR check in-job |
| 4 | Workflow artifacts of a public repository can be downloaded by any signed-in user (stage1, lc shards, raw candidates) | FIXED: intermediates pass through the Actions cache, entries deleted after use |
| 4b | zvar_in_xray.csv (ids, positions, periods of every raw candidate) was published readable | FIXED: sealed. Deviation from the brief's copy-to-zvar/in_xray.csv step, which is no longer needed because xray-final does the ZVAR check itself |
| R2 | Cache entries could be restored by a fork pull request that runs without approval | ANSWERED: residual risk; entries live only between merge and xray-final. Closed fully by requiring approval for all outside contributors' workflow runs (repository setting, owner's choice) |
| 9 | No concurrency group | FIXED: both workflows share group `xray`; push RUN and FINAL separately |
| R8 | zvar/in_dr4search.csv and zvar/in_wd11.csv are plaintext on dr4-engine | ANSWERED: outside this task; reported to the owner |
