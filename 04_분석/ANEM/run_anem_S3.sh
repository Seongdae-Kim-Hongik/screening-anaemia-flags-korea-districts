#!/bin/bash
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
RCLOG="$L/run_anem_rc.log"; rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
F=$(python3 -c "import pandas as pd;J=pd.read_csv('$L/gate/tables/G02_cell_jump_flags.csv');print(int(J['var'].isin(['anem_cases','anem_exam']).sum()))"); [ "$F" = 0 ] || { rcl B7_assert 1; exit 1; }
V=${1:-std3}; mkdir -p "$L/logs"
cd "$SC"; ST_VER=$V ST_SENS_LITE=1 ST_MV_N=2 ST_MV_DEFER=1 ./rslot.sh Rscript 81_fit_inla_anem.R ANEM > "$L/logs/81_S3lite_$V.log" 2>&1; rc=$?; rcl "81_S3lite_$V" $rc; exit $rc
