#!/bin/bash
for k in H first 0.1; do [ -f sf_2048_$k.json ] || OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NEWTON_WORKERS=2 python3 seed.py 2048 $k >> seed.log 2>&1; done
./scan_chain.sh j2048.txt
