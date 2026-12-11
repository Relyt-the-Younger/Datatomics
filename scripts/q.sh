#!/bin/sh
# usage: q.sh queuefile ; each line: COND SEED [extra args]
cat "$1" | xargs -P 4 -L 1 sh -c 'n=$(echo "$@" | tr " " "_" | tr -d "-"); python3 -m datatomics.run --cond $0 --seed "$@" --epochs 30000 --out runs/m1 > runs/log_$0_$n.log 2>&1'
