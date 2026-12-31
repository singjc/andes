# No-flag pairs, read with scripts/nfread.py

Each section is the verbatim output for one grading file (r96/eval/<name>.json on the cluster). Keep pairs: slot pkb (ccb8fcee), default depth. Fair-vote pairs: slot vln2 (1800fdd9), default depth.

## kd100-CI-exploris.json: pkb-ms1-q0 -> pkb-ms1-q1 (CI-exploris)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 47,242 | 0.518 % | 51,298 | 0.547 % | +8.6 % | 6/6 |
| 0.01 | 50,661 | 0.973 % | 55,266 | 1.020 % | +9.1 % | 6/6 |
matched at baseline FDP 0.973 % (its alpha 0.01): 50,661 -> 54,869 (+8.3 %)
matched at baseline FDP 0.518 % (its alpha 0.005): 47,242 -> 50,597 (+7.1 %)
time pkb-ms1-q0: wall 133.6 min, peak 53.4 GB, cpu_eff 0.36
time pkb-ms1-q1: wall 135.8 min, peak 56.3 GB, cpu_eff 0.35

