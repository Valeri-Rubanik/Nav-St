#!/bin/bash
# runs list of "kern alpha S A T" lines, skips finished (checkpoint = output json)
while read k a s A T; do f="dyn_${k}_al${a}_S${s}_A${A}_N1024.json"; [ -f "$f" ] && continue; OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NEWTON_WORKERS=2 WALL=900 python3 sat_dyn.py $k $a $s $A $T >> dyn.log 2>&1; done < $1
