#!/usr/bin/env bash
# MM/GBSA и вычислительное аланиновое сканирование barstar (gmx_MMPBSA) по траектории WT.
# Для каждой мутации остаток заменяется на Ala в каждом кадре (без новой MD),
# ΔΔG = ΔG_bind(мутант) - ΔG_bind(WT). Модель растворителя GB (igb=5), 0.15 M.
# Окружение: conda activate ib-md && conda activate --stack ib-mmpbsa
#   bash scripts/11_alanine_scan.sh 1                  # реплика 1, мутанты по умолчанию
#   MUTANTS="39" NFRAMES=20 bash scripts/11_alanine_scan.sh 2
source "$(dirname "$0")/config.sh"
REP=${1:-1}
MUTANTS=${MUTANTS:-"29 35 39 76"}   # остатки barstar: Y29, D35, D39, E76
NFRAMES=${NFRAMES:-50}
SKIP=${SKIP:-500}                   # пс в начале траектории, которые не используются
command -v gmx_MMPBSA > /dev/null || { echo "Нет gmx_MMPBSA: conda activate --stack ib-mmpbsa" >&2; exit 1; }
# Расчёт последовательный, MPI не нужен; UCX из OpenMPI иногда роняет python (Segmentation fault)
export OMPI_MCA_pml=^ucx OMPI_MCA_osc=^ucx OMPI_MCA_btl=^uct

SETUP="$SYSDIR/WT/setup"; RUN="$SYSDIR/WT/rep$REP"
cd "$RUN"; T="$RUN/$(pick_traj)"
OUT="$RUN/alascan" && mkdir -p "$OUT" && cd "$OUT"

# Номера групп Barnase и Barstar в index.ndx (gmx_MMPBSA принимает номера, а не имена)
grp() { awk -v g="[ $1 ]" '/^\[/ {n++} $0 == g {print n - 1; exit}' "$SETUP/index.ndx"; }
REC=$(grp Barnase); LIG=$(grp Barstar)

# Кадры: после SKIP пс, равномерно около NFRAMES штук
read -r NTOT DT < <($GMX check -f "$T" 2>&1 | tr '\r' '\n' \
  | awk '/^Coords/ {n=$2} /^Step/ {dt=$3} END {print n, dt}')
FIRST=$(( SKIP / ${DT%.*} + 1 ))
INTERVAL=$(( (NTOT - FIRST) / NFRAMES )); (( INTERVAL < 1 )) && INTERVAL=1
echo "Траектория: $T ($NTOT кадров по $DT пс); кадры с $FIRST, каждый $INTERVAL-й"

for r in $MUTANTS; do
  cat > mmpbsa_$r.in << EOF
&general
sys_name="WT_rep${REP}_${r}A", startframe=$FIRST, interval=$INTERVAL,
temperature=300, verbose=1,
/
&gb
igb=5, saltcon=0.150,
/
&alanine_scanning
mutant_res="B:$r",
/
EOF
  gmx_MMPBSA -O -nogui -i mmpbsa_$r.in -cs "$RUN/md.tpr" -ci "$SETUP/index.ndx" \
     -cg "$REC" "$LIG" -ct "$T" -cp "$SETUP/topol.top" \
     -o result_$r.dat -eo result_$r.csv > gmx_MMPBSA_$r.log 2>&1 \
    || { echo "Ошибка для остатка $r, см. $OUT/gmx_MMPBSA_$r.log" >&2; exit 1; }
  rm -f _GMXMMPBSA_*
done

echo
echo "== MM/GBSA, WT (ккал/моль):"
grep -m1 -E "^ *ΔTOTAL" result_${MUTANTS%% *}.dat
echo "== Аланиновое сканирование barstar (мутант − WT, ккал/моль; энтропия не учитывается):"
for r in $MUTANTS; do grep -h -A1 "RESULT OF ALANINE SCANNING" result_$r.dat | paste -sd' '; done
