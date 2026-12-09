#!/bin/bash
while read N k S; do OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NEWTON_WORKERS=2 python3 sat_scan.py $N $k $S >> scan_${N}_${k}.log 2>&1; done < $1
