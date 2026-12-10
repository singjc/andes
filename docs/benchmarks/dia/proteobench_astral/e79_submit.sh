#!/bin/bash
# Submits the e79 chain: build, then per arm search -> extract -> finalize -> rt and the entrapment chain, then eval.
S=/nfs/research/juan/singj/ionquant-20261130; cd $S; cp ta/e79.sh e79.sh; mkdir -p logs79
sb() { sbatch --parsable "$@"; }
B=$(sb -J e79b -t 2:00:00 --mem=48G -c 16 -o logs79/build_%j.out --wrap "bash $S/e79.sh ctl build"); echo build $B
RTS=""
for a in ctl span; do
  SR=$(sb -J e79s$a --dependency=afterok:$B --array=1-12 -t 1:30:00 --mem=48G -c 16 -o logs79/search_${a}_%A_%a.out --wrap "bash $S/e79.sh $a search")
  EX=$(sb -J e79x$a --dependency=afterok:$SR --array=1-12 -t 1:30:00 --mem=48G -c 16 -o logs79/extract_${a}_%A_%a.out --wrap "bash $S/e79.sh $a extract")
  FI=$(sb -J e79f$a --dependency=afterok:$EX --array=1-6 -t 2:00:00 --mem=64G -c 16 -o logs79/fin_${a}_%A_%a.out --wrap "bash $S/e79.sh $a finalize")
  RT=$(sb -J e79r$a --dependency=afterok:$FI --array=1-6 -t 1:00:00 --mem=32G -c 4 -o logs79/rt_${a}_%A_%a.out --wrap "bash $S/e79.sh $a rt")
  ES=$(sb -J e79es$a --dependency=afterok:$B --array=1-3 -t 2:00:00 --mem=80G -c 14 -o logs79/ents_${a}_%A_%a.out --wrap "bash $S/e79.sh $a ent_search")
  EE=$(sb -J e79ex$a --dependency=afterok:$ES --array=1-3 -t 2:00:00 --mem=80G -c 14 -o logs79/entx_${a}_%A_%a.out --wrap "bash $S/e79.sh $a ent_extract")
  EF=$(sb -J e79ef$a --dependency=afterok:$EE --array=1-3 -t 2:00:00 --mem=96G -c 14 -o logs79/entf_${a}_%A_%a.out --wrap "bash $S/e79.sh $a ent_finalize")
  EV=$(sb -J e79ev$a --dependency=afterok:$EF -t 0:30:00 --mem=16G -c 2 -o logs79/entev_${a}_%j.out --wrap "bash $S/e79.sh $a ent_eval")
  echo "$a search $SR extract $EX finalize $FI rt $RT ent_search $ES ent_extract $EE ent_finalize $EF ent_eval $EV"
  RTS="$RTS:$RT"
done
V=$(sb -J e79eval --dependency=afterok$RTS -t 2:00:00 --mem=64G -c 4 -o logs79/eval_%j.out --wrap "bash $S/e79.sh ctl eval"); echo eval $V
