#!/bin/bash
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
T=ANEM; M=${VER_MAIN:-std3}; RS="$SC/rslot.sh"; RCLOG="$L/run_anem_rc.log"; LG="$L/logs"; mkdir -p "$LG"
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
bash -n "$0" || { rcl rest_precheck_bash 1; exit 1; }
for f in 81_fit_inla_anem.R 81R_anem_refit_lik.R 85_window_maps.R 88g_sens_suite.R 88h_ppc_varpart.R 88k_struct_kh.R 88k_struct_kh_anem.R 88X_anem_extra.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "precheck_parse_$f" 1; exit 1; }; done
rcl "rest_precheck M=$M" 0
export TAG=$T ST_VER=$M ST_THREADS=1 ST_GRAPH="$L/graph_593.graph" SK_RSLOTS=1 NCO=PERIO
cd "$SC"
rm -f "$L/results_$M/S7_multiverse_specs.csv"
ST_MV_DEFER=1 ST_MV_PARTS=1 $RS Rscript 81_fit_inla_anem.R $T > "$LG/81_main_$M.log" 2>&1; rcl "81_main_$M" $?
if [ "$M" = std3 ]; then VERS="s577 s2 sc sexE x2021 smaid s1824 soutl"; else VERS="v2s577 v2s2 v2sc v2sexE v2x2021 v2smaid v2s1824 v2soutl"; fi
for V in $VERS; do ( if [ $V = s577 ]; then unset ST_GRAPH; fi; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 ST_MV_DEFER=1 $RS Rscript 81_fit_inla_anem.R $T ) > "$LG/81_$V.log" 2>&1; rcl "81_$V" $?; done
$RS Rscript 81R_anem_refit_lik.R $T > "$LG/81R_$M.log" 2>&1; rcl 81R_refit_lik $?
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T $M) > "$LG/87.log" 2>&1; rcl 87_window_grid $?
$RS Rscript 85_window_maps.R $T $M > "$LG/85.log" 2>&1; rcl 85_window_maps $?
(cd "$SK" && python3 01_스크립트/86_yearly_maps_ehsa.py $T $M) > "$LG/86.log" 2>&1; rcl 86_yearly_maps_ehsa $?
(cd "$SK" && ST_VER=$M python3 01_스크립트/86b_ehsa_modified_mk_anem.py) > "$LG/86b.log" 2>&1; rcl 86b_ehsa_mk $?
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T $M PERIO) > "$LG/88gprep.log" 2>&1; rcl 88g_sens_prep $?
for X in A B C; do EXG=$X $RS Rscript 88X_anem_extra.R > "$LG/88X_$X.log" 2>&1; rcl "88X_$X" $?; done
for G in nb struct kh; do $RS Rscript 88k_struct_kh.R $G > "$LG/88k_$G.log" 2>&1; rcl "88k_$G" $?; done
if grep -q 'KH_typeII FAILED\|KH_typeIV FAILED' "$LG/88k_kh.log"; then KH_INIT=0 $RS Rscript 88k_struct_kh_anem.R kh > "$LG/88k_kh_init0.log" 2>&1; rcl 88k_kh_init0 $?; fi
ST_MV_RANGE=1-200 $RS Rscript 81_fit_inla_anem.R $T > "$LG/81_mv_1-200.log" 2>&1; rcl 81_mv_1-200 $?
ST_MV_PARTS=1 $RS Rscript 81_fit_inla_anem.R $T > "$LG/81_merge.log" 2>&1; rcl 81_S7_merge $?
test -s "$L/results_$M/S7_multiverse_summary.csv" || rcl S7_summary_missing 1
for G in 1 2 3 4 5 6; do GROUP=$G $RS Rscript 88g_sens_suite.R > "$LG/88g_$G.log" 2>&1; rcl "88g_$G" $?; done
$RS Rscript 88h_ppc_varpart.R > "$LG/88h.log" 2>&1; rcl 88h $?
$RS Rscript 88k_struct_kh.R review > "$LG/88k_review.log" 2>&1; rcl 88k_review $?
(cd "$SK" && TAG=$T ST_VER=$M python3 01_스크립트/89g_sens_combine.py $T $M) > "$LG/89g.log" 2>&1; rcl 89g_sens_combine $?
rcl ALL_DONE 0; echo ALL_DONE
