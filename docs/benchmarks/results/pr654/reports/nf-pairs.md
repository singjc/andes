# No-flag pairs, read with scripts/nfread.py

Regenerated from every grading file in r96/eval-nf/ (copied from r96/eval/ on the cluster). Keep pairs (kd100-*): slot pkb (ccb8fcee), default depth. Fair-vote pairs (vnorm2-*): slot vln2 (1800fdd9), default depth. Regenerate with: python3 scripts/nfread.py r96/eval-nf/*.json

## r96/eval-nf/k14-CI-diapasef.json: pkb-ms14-q0 -> pkb-ms14-q1 (CI-diapasef)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 74,293 | 0.464 % | 74,526 | 0.465 % | +0.3 % | 6/6 |
| 0.01 | 78,082 | 0.962 % | 78,436 | 0.931 % | +0.5 % | 6/6 |
matched at baseline FDP 0.962 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.464 % (its alpha 0.005): 74,293 -> 74,487 (+0.3 %)
time pkb-ms14-q0: wall 377.9 min, peak 129.2 GB, cpu_eff 0.54
time pkb-ms14-q1: wall 410.3 min, peak 129.1 GB, cpu_eff 0.51

## r96/eval-nf/k14-D1.json: pkb-ms14-q0 -> pkb-ms14-q1 (D1)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 78,972 | 0.472 % | 79,642 | 0.512 % | +0.8 % | 3/3 |
| 0.01 | 84,588 | 0.982 % | 85,292 | 1.022 % | +0.8 % | 3/3 |
matched at baseline FDP 0.982 % (its alpha 0.01): 84,588 -> 84,845 (+0.3 %)
matched at baseline FDP 0.472 % (its alpha 0.005): 78,972 -> 77,957 (-1.3 %)
time pkb-ms14-q0: wall 161.2 min, peak 128.9 GB, cpu_eff 0.54
time pkb-ms14-q1: wall 171.7 min, peak 129.0 GB, cpu_eff 0.51

## r96/eval-nf/k14-D6.json: pkb-ms14-q0 -> pkb-ms14-q1 (D6)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 18,610 | 0.501 % | 19,119 | 0.419 % | +2.7 % | 4/4 |
| 0.01 | 22,328 | 0.980 % | 22,788 | 0.892 % | +2.1 % | 4/4 |
matched at baseline FDP 0.980 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.501 % (its alpha 0.005): 18,610 -> 19,755 (+6.2 %)
time pkb-ms14-q0: wall 63.8 min, peak 68.5 GB, cpu_eff 0.40
time pkb-ms14-q1: wall 66.3 min, peak 71.3 GB, cpu_eff 0.38

## r96/eval-nf/k14s7-D1.json: pkb-ms14-q0-s7 -> pkb-ms14-q1-s7 (D1)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 78,778 | 0.450 % | 78,950 | 0.428 % | +0.2 % | 3/3 |
| 0.01 | 84,426 | 0.925 % | 85,037 | 0.936 % | +0.7 % | 3/3 |
matched at baseline FDP 0.925 % (its alpha 0.01): 84,426 -> 84,901 (+0.6 %)
matched at baseline FDP 0.450 % (its alpha 0.005): 78,778 -> 79,211 (+0.5 %)
time pkb-ms14-q0-s7: wall 160.6 min, peak 128.7 GB, cpu_eff 0.54
time pkb-ms14-q1-s7: wall 175.0 min, peak 128.8 GB, cpu_eff 0.52

## r96/eval-nf/k20-CI-diapasef.json: pkb-ms20-q0 -> pkb-ms20-q1 (CI-diapasef)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 79,425 | 0.482 % | 79,319 | 0.464 % | -0.1 % | 6/6 |
| 0.01 | 83,481 | 0.987 % | 83,684 | 0.961 % | +0.2 % | 6/6 |
matched at baseline FDP 0.987 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.482 % (its alpha 0.005): 79,425 -> 79,474 (+0.1 %)
time pkb-ms20-q0: wall 421.4 min, peak 155.9 GB, cpu_eff 0.53
time pkb-ms20-q1: wall 449.6 min, peak 155.8 GB, cpu_eff 0.50

## r96/eval-nf/k20-D1.json: pkb-ms20-q0 -> pkb-ms20-q1 (D1)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 85,316 | 0.476 % | 85,963 | 0.490 % | +0.8 % | 3/3 |
| 0.01 | 91,431 | 0.937 % | 92,045 | 0.978 % | +0.7 % | 3/3 |
matched at baseline FDP 0.937 % (its alpha 0.01): 91,431 -> 91,529 (+0.1 %)
matched at baseline FDP 0.476 % (its alpha 0.005): 85,316 -> 85,426 (+0.1 %)
time pkb-ms20-q0: wall 182.4 min, peak 154.9 GB, cpu_eff 0.54
time pkb-ms20-q1: wall 199.6 min, peak 154.8 GB, cpu_eff 0.51

## r96/eval-nf/k20-D6.json: pkb-ms20-q0 -> pkb-ms20-q1 (D6)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 18,840 | 0.427 % | 19,102 | 0.537 % | +1.4 % | 4/4 |
| 0.01 | 22,740 | 0.998 % | 23,268 | 1.010 % | +2.3 % | 4/4 |
matched at baseline FDP 0.998 % (its alpha 0.01): 22,740 -> 23,165 (+1.9 %)
matched at baseline FDP 0.427 % (its alpha 0.005): 18,840 -> 17,351 (-7.9 %)
time pkb-ms20-q0: wall 72.3 min, peak 76.3 GB, cpu_eff 0.38
time pkb-ms20-q1: wall 78.5 min, peak 77.5 GB, cpu_eff 0.37

## r96/eval-nf/k20s7-D6.json: pkb-ms20-q0-s7 -> pkb-ms20-q1-s7 (D6)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 18,555 | 0.425 % | 19,114 | 0.435 % | +3.0 % | 4/4 |
| 0.01 | 22,418 | 0.911 % | 22,980 | 0.883 % | +2.5 % | 4/4 |
matched at baseline FDP 0.911 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.425 % (its alpha 0.005): 18,555 -> 18,912 (+1.9 %)
time pkb-ms20-q0-s7: wall 73.2 min, peak 73.9 GB, cpu_eff 0.38
time pkb-ms20-q1-s7: wall 76.1 min, peak 76.6 GB, cpu_eff 0.37

## r96/eval-nf/kd100-CI-astral.json: pkb-ms1-q0 -> pkb-ms1-q1 (CI-astral)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 197,054 | 0.477 % | 197,559 | 0.465 % | +0.3 % | 6/6 |
| 0.01 | 208,505 | 0.921 % | 209,407 | 0.908 % | +0.4 % | 6/6 |
matched at baseline FDP 0.921 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.477 % (its alpha 0.005): 197,054 -> 197,879 (+0.4 %)
time pkb-ms1-q0: wall 206.5 min, peak 117.9 GB, cpu_eff 0.42
time pkb-ms1-q1: wall 220.5 min, peak 123.5 GB, cpu_eff 0.39

## r96/eval-nf/kd100-CI-diapasef.json: pkb-ms8-q0 -> pkb-ms8-q1 (CI-diapasef)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 63,490 | 0.449 % | 63,842 | 0.442 % | +0.6 % | 6/6 |
| 0.01 | 66,787 | 0.913 % | 67,392 | 0.911 % | +0.9 % | 6/6 |
matched at baseline FDP 0.913 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.449 % (its alpha 0.005): 63,490 -> 63,898 (+0.6 %)
time pkb-ms8-q0: wall 314.1 min, peak 110.2 GB, cpu_eff 0.53
time pkb-ms8-q1: wall 343.0 min, peak 116.1 GB, cpu_eff 0.51

## r96/eval-nf/kd100-CI-exploris.json: pkb-ms1-q0 -> pkb-ms1-q1 (CI-exploris)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 47,242 | 0.518 % | 51,298 | 0.547 % | +8.6 % | 6/6 |
| 0.01 | 50,661 | 0.973 % | 55,266 | 1.020 % | +9.1 % | 6/6 |
matched at baseline FDP 0.973 % (its alpha 0.01): 50,661 -> 54,869 (+8.3 %)
matched at baseline FDP 0.518 % (its alpha 0.005): 47,242 -> 50,597 (+7.1 %)
time pkb-ms1-q0: wall 133.6 min, peak 53.4 GB, cpu_eff 0.36
time pkb-ms1-q1: wall 135.8 min, peak 56.3 GB, cpu_eff 0.35

## r96/eval-nf/kd100-D1.json: pkb-ms8-q0 -> pkb-ms8-q1 (D1)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 67,331 | 0.484 % | 67,628 | 0.471 % | +0.4 % | 3/3 |
| 0.01 | 71,744 | 0.953 % | 72,263 | 0.978 % | +0.7 % | 3/3 |
matched at baseline FDP 0.953 % (its alpha 0.01): 71,744 -> 72,033 (+0.4 %)
matched at baseline FDP 0.484 % (its alpha 0.005): 67,331 -> 67,748 (+0.6 %)
time pkb-ms8-q0: wall 137.9 min, peak 105.8 GB, cpu_eff 0.54
time pkb-ms8-q1: wall 149.2 min, peak 106.6 GB, cpu_eff 0.51

## r96/eval-nf/kd100-PXD002952.json: pkb-ms1-q0 -> pkb-ms1-q1 (PXD002952)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 44,433 | 0.435 % | 45,726 | 0.443 % | +2.9 % | 6/6 |
| 0.01 | 47,996 | 0.931 % | 49,300 | 0.932 % | +2.7 % | 6/6 |
matched at baseline FDP 0.931 % (its alpha 0.01): 47,996 -> 49,293 (+2.7 %)
matched at baseline FDP 0.435 % (its alpha 0.005): 44,433 -> 45,532 (+2.5 %)
time pkb-ms1-q0: wall 281.5 min, peak 64.0 GB, cpu_eff 0.34
time pkb-ms1-q1: wall 288.7 min, peak 67.9 GB, cpu_eff 0.33

## r96/eval-nf/vnorm2-CI-astral.json: vnorm2-ms1-v0 -> vnorm2-ms1-v1 (CI-astral)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 197,054 | 0.477 % | 196,874 | 0.467 % | -0.1 % | 6/6 |
| 0.01 | 208,505 | 0.921 % | 208,455 | 0.919 % | -0.0 % | 6/6 |
matched at baseline FDP 0.921 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.477 % (its alpha 0.005): 197,054 -> 197,117 (+0.0 %)
time vnorm2-ms1-v0: wall 207.0 min, peak 118.3 GB, cpu_eff 0.42
time vnorm2-ms1-v1: wall 205.5 min, peak 117.3 GB, cpu_eff 0.41

## r96/eval-nf/vnorm2-CI-diapasef.json: vnorm2-ms8-v0 -> vnorm2-ms8-v1 (CI-diapasef)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 63,490 | 0.449 % | 64,413 | 0.456 % | +1.5 % | 6/6 |
| 0.01 | 66,787 | 0.913 % | 67,895 | 0.926 % | +1.7 % | 6/6 |
matched at baseline FDP 0.913 % (its alpha 0.01): 66,787 -> 67,794 (+1.5 %)
matched at baseline FDP 0.449 % (its alpha 0.005): 63,490 -> 64,265 (+1.2 %)
time vnorm2-ms8-v0: wall 323.2 min, peak 110.7 GB, cpu_eff 0.54
time vnorm2-ms8-v1: wall 337.8 min, peak 115.3 GB, cpu_eff 0.53

## r96/eval-nf/vnorm2-CI-exploris.json: vn2x-ms1-v0 -> vn2x-ms1-v1 (CI-exploris)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 47,242 | 0.518 % | 46,823 | 0.478 % | -0.9 % | 6/6 |
| 0.01 | 50,661 | 0.973 % | 50,532 | 0.919 % | -0.3 % | 6/6 |
matched at baseline FDP 0.973 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.518 % (its alpha 0.005): 47,242 -> 47,159 (-0.2 %)
time vn2x-ms1-v0: wall 128.6 min, peak 53.2 GB, cpu_eff 0.36
time vn2x-ms1-v1: wall 136.2 min, peak 56.1 GB, cpu_eff 0.36

## r96/eval-nf/vnorm2-D1.json: vnorm2-ms8-v0 -> vnorm2-ms8-v1 (D1)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 67,331 | 0.484 % | 67,365 | 0.403 % | +0.0 % | 3/3 |
| 0.01 | 71,744 | 0.953 % | 72,166 | 0.830 % | +0.6 % | 3/3 |
matched at baseline FDP 0.953 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.484 % (its alpha 0.005): 67,331 -> 68,282 (+1.4 %)
time vnorm2-ms8-v0: wall 134.8 min, peak 107.1 GB, cpu_eff 0.54
time vnorm2-ms8-v1: wall 144.7 min, peak 113.8 GB, cpu_eff 0.54

## r96/eval-nf/vnorm2-PXD002952.json: vnorm2-ms1-v0 -> vnorm2-ms1-v1 (PXD002952)
| alpha | baseline N | FDP | treated N | FDP | change | runs |
|---|---|---|---|---|---|---|
| 0.005 | 44,433 | 0.435 % | 46,812 | 0.453 % | +5.4 % | 6/6 |
| 0.01 | 47,996 | 0.931 % | 50,700 | 0.916 % | +5.6 % | 6/6 |
matched at baseline FDP 0.931 % (its alpha 0.01): outside the treated curve
matched at baseline FDP 0.435 % (its alpha 0.005): 44,433 -> 46,307 (+4.2 %)
time vnorm2-ms1-v0: wall 246.5 min, peak 64.2 GB, cpu_eff 0.35
time vnorm2-ms1-v1: wall 353.7 min, peak 83.2 GB, cpu_eff 0.32

