#!/usr/bin/env bash
# Контроль качества: EM, температура в NVT, давление и плотность в NPT
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
cd "$SYSDIR/$SYS/rep$REP" && mkdir -p qc

echo "Potential" | $GMX energy -f ../setup/em.edr -o qc/em_potential.xvg   > /dev/null 2>&1
grep -E "converged|Potential Energy|Maximum force" ../setup/em.log > qc/em.txt
echo "Temperature" | $GMX energy -f nvt.edr -o qc/nvt_temperature.xvg     > qc/nvt.txt 2>&1
printf "Pressure\nDensity\n\n" | $GMX energy -f npt.edr -o qc/npt_pressure_density.xvg > qc/npt.txt 2>&1
printf "Temperature\nPressure\nDensity\nPotential\n\n" | $GMX energy -f md.edr -o qc/md_thermo.xvg > qc/md.txt 2>&1

echo "== em (финальные значения)"; cat qc/em.txt
for f in nvt npt md; do
  echo "== $f"; grep -E "^(Potential|Temperature|Pressure|Density) " qc/$f.txt
done
