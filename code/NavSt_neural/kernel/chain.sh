#!/bin/bash
N=$1; shift
for t in "$@"; do python3 edge_ck.py $N $t > eck_${N}_${t}.log 2>&1; done
