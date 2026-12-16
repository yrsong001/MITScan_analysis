#!/bin/sh
# Figures 1-2: MITScan vs Wald and LRT.
# Figure 1: N = 50, 100, 200, 500 x gamma0 = -2..2; each setting runs on one core (about 0.8 GB at N = 500), two at a time.
# Figure 2: the same grid x beta2 = 0.01, 0.05, 0.1, 0.2, 0.3, on [cores] cores.
# About 7 h on 6 cores; finished settings are skipped on a rerun.  Usage: sh simulations/run_fig12.sh [cores]
cd "$(dirname "$0")"; C=${1:-6}; JOBS=$(( C < 2 ? C : 2 )); mkdir -p results
for N in 500 200 100 50; do for g in -2 -1 0 1 2; do
  [ -f "results/fig1_N${N}_g${g}.csv" ] || echo "$N $g"
done; done | xargs -P "$JOBS" -n 2 sh -c 'Rscript fig1_null_sim.R "$0" "$1" > "results/log_fig1_N$0_g$1.txt" 2>&1 || echo "failed fig1 N=$0 g=$1"'
for N in 50 100 200 500; do for g in -2 -1 0 1 2; do for b in 0.01 0.05 0.1 0.2 0.3; do
  [ -f "results/fig2_N${N}_g${g}_b${b}.csv" ] && continue
  Rscript fig2_power_sim.R $N $g $b $C > /dev/null 2>&1 || echo "failed fig2 N=$N g=$g b=$b"
done; done; done
Rscript -e 'for (f in c("fig1", "fig2")) { x = list.files("results", paste0("^", f, "_N[0-9]+_g-?[0-9]+(_b[0-9.]+)?[.]csv$"), full.names=TRUE)
  write.csv(do.call(rbind, lapply(x, read.csv)), sprintf("results/%s_all.csv", f), row.names=FALSE) }'
mkdir -p ../figures
Rscript plot_fig12.R results ../figures      # -> Figure1_type1_time.pdf, Figure2_power.pdf
