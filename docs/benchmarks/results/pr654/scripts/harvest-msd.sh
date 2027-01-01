#!/bin/bash
# harvest-msd.sh: when both msd arms of a set have ended, submit one grader with DIA-NN and the pkb
# baselines; when the grader ends, fetch its JSON. One progress event per landed set.
S=/home/singjc/.jcode/scratch/msd; mkdir -p $S
cd /home/singjc/.jcode/scratch/pridebench
declare -A A=([D6]="63883052,63883053" [D6h]="63883054,63883055" [D9]="63883056,63883057" [D1]="63883058,63883059" [CI-diapasef]="63883060,63883061")
declare -A G=()
while [ ${#A[@]} -gt 0 ] || [ ${#G[@]} -gt 0 ]; do
  for ds in "${!A[@]}"; do
    st=$(CX_TIMEOUT=120 ./cx.sh "sacct -j ${A[$ds]} -X -n -P -o State" 2>/dev/null)
    echo "$st" | grep -qE "PENDING|RUNNING" && continue
    echo "$st" | grep -q "[A-Z]" || continue
    id=$(CX_TIMEOUT=120 ./cx.sh "cd /nfs/research/juan/singj/pr654 && sbatch --parsable -o gmsd-$ds-%j.out grade96.sbatch $ds 'diann pkb-ms1-q0 pkb-ms20-q0 msd-ms20-q0 msd-ms0-q0' msd-$ds" 2>/dev/null | tr -dc 0-9)
    [ -n "$id" ] || continue
    echo "JCODE_PROGRESS {\"message\":\"arms of $ds ended ($(echo $st | tr '\n' ' ')); grader $id\"}"
    G[$id]=$ds; unset "A[$ds]"
  done
  for id in "${!G[@]}"; do
    s=$(CX_TIMEOUT=120 ./cx.sh "sacct -j $id -X -n -P -o State" 2>/dev/null)
    case "$s" in
      *COMPLETED*|*FAILED*|*CANCELLED*|*TIMEOUT*)
        ds=${G[$id]}
        timeout 180 scp -q codon:/nfs/research/juan/singj/pr654/r96/eval/msd-$ds.json $S/ 2>/dev/null
        echo "JCODE_PROGRESS {\"message\":\"landed msd-$ds ($s)\"}"
        unset "G[$id]" ;;
    esac
  done
  sleep 300
done
echo done
