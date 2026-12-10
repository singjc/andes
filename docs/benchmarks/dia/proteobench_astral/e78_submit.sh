#!/bin/bash
# Submits the e78 chain: build, then per arm search -> extract -> finalize -> rt and the entrapment chain, then eval.
S=/nfs/research/juan/singj/ionquant-20261130; cd $S; cp ta/e78.sh e78.sh; mkdir -p logs78
sb() { sbatch --parsable "$@"; }
B=$(sb -J e78b -t 2:00:00 --mem=48G -c 16 -o logs78/build_%j.out --wrap "bash $S/e78.sh ctl build"); echo build $B
RTS=""; EVS=""
for a in ctl ssl; do
  SR=$(sb -J e78s$a --dependency=afterok:$B --array=1-12 -t 1:30:00 --mem=40G -c 16 -o logs78/search_${a}_%A_%a.out --wrap "bash $S/e78.sh $a search")
  EX=$(sb -J e78x$a --dependency=afterok:$SR --array=1-12 -t 1:30:00 --mem=40G -c 16 -o logs78/extract_${a}_%A_%a.out --wrap "bash $S/e78.sh $a extract")
  FI=$(sb -J e78f$a --dependency=afterok:$EX --array=1-6 -t 2:00:00 --mem=64G -c 16 -o logs78/fin_${a}_%A_%a.out --wrap "bash $S/e78.sh $a finalize")
  RT=$(sb -J e78r$a --dependency=afterok:$FI --array=1-6 -t 1:00:00 --mem=32G -c 4 -o logs78/rt_${a}_%A_%a.out --wrap "bash $S/e78.sh $a rt")
  ES=$(sb -J e78es$a --dependency=afterok:$B --array=1-3 -t 2:00:00 --mem=72G -c 14 -o logs78/ents_${a}_%A_%a.out --wrap "bash $S/e78.sh $a ent_search")
  EE=$(sb -J e78ex$a --dependency=afterok:$ES --array=1-3 -t 2:00:00 --mem=72G -c 14 -o logs78/entx_${a}_%A_%a.out --wrap "bash $S/e78.sh $a ent_extract")
  EF=$(sb -J e78ef$a --dependency=afterok:$EE --array=1-3 -t 2:00:00 --mem=96G -c 14 -o logs78/entf_${a}_%A_%a.out --wrap "bash $S/e78.sh $a ent_finalize")
  EV=$(sb -J e78ev$a --dependency=afterok:$EF -t 0:30:00 --mem=16G -c 2 -o logs78/entev_${a}_%j.out --wrap "bash $S/e78.sh $a ent_eval")
  echo "$a search $SR extract $EX finalize $FI rt $RT ent_search $ES ent_extract $EE ent_finalize $EF ent_eval $EV"
  RTS="$RTS:$RT"; EVS="$EVS:$EV"
done
V=$(sb -J e78eval --dependency=afterok$RTS -t 1:00:00 --mem=48G -c 4 -o logs78/eval_%j.out --wrap "bash $S/e78.sh ctl eval"); echo eval $V
