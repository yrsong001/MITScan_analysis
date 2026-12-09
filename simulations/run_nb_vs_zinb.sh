#!/bin/sh
# Supplementary Figures S1-S2: ZINB (MITScan) vs NB score tests.
# Grid as in the paper: N = 50, 100, 200, 500; gamma0 = -2..2; beta2 = 0.01-0.3; 500 signal pairs,
# 1,000 genes, L = 20 permutations. About 1-2 h on 4 cores.  Usage: sh simulations/run_nb_vs_zinb.sh [no_cores]
cd "$(dirname "$0")"; C=${1:-4}; mkdir -p results
for N in 50 100 200 500; do for g in -2 -1 0 1 2; do for b in 0.01 0.05 0.1 0.2 0.3; do
  [ -f "results/nbcmp_N${N}_g${g}_b${b}.csv" ] && continue
  Rscript nb_vs_zinb_sim.R $N $g $b $C 1000 500 20 > /dev/null 2>&1 || echo "failed N=$N g=$g b=$b"
done; done; done
Rscript -e 'f=list.files("results","^nbcmp_N",full.names=TRUE); write.csv(do.call(rbind,lapply(f,read.csv)),"results/nbcmp_all.csv",row.names=FALSE)'
mkdir -p ../figures
Rscript plot_nb_compare.R results/nbcmp_all.csv ../figures/nb_compare     # -> nb_compare_type1 (S1), nb_compare_power (S2)
