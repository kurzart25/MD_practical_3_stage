#!/usr/bin/env bash
# Энергия взаимодействия (Coulomb-SR и LJ-SR) между группами атомов.
# Траектория пересчитывается (mdrun -rerun) с energygrps; на GPU energygrps
# не поддерживаются, поэтому пересчёт идёт на CPU.
#
# ВАЖНО: это НЕ свободная энергия связывания. Нет энтропии, нет цены
# десольватации, а дальнодействующая часть PME не раскладывается по группам.
# Величина полезна как качественная иллюстрация: какие группы "держат" комплекс.
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
SETUP="$SYSDIR/$SYS/setup"
cd "$SYSDIR/$SYS/rep$REP" && mkdir -p analysis
if [[ -f md.xtc ]]; then T=md.xtc; else T=$(pick_traj); fi

{ grep -v -E "^(continuation|nstenergy|nstcalcenergy|nstxout-compressed)" "$MDP/md.mdp"
  echo "continuation            = yes"
  echo "nstcalcenergy           = 1"
  echo "nstenergy               = 1"
  echo "nstxout-compressed      = 0"
  echo "energygrps              = Barnase Res39 Barstar_no39 Water_and_ions"
} > rerun.mdp

$GMX grompp -f rerun.mdp -c npt.gro -p "$SETUP/topol.top" -n "$SETUP/index.ndx" -o rerun.tpr
$GMX mdrun -s rerun.tpr -rerun "$T" -deffnm rerun -nb cpu ${RERUN_FLAGS:-}

printf "%s\n" "Coul-SR:Barnase-Res39" "LJ-SR:Barnase-Res39" \
              "Coul-SR:Barnase-Barstar_no39" "LJ-SR:Barnase-Barstar_no39" \
              "Coul-SR:Res39-Water_and_ions" "" \
  | $GMX energy -f rerun.edr -o analysis/interaction_energy.xvg > analysis/interaction_energy.txt 2>&1

echo "Средние, кДж/моль (Res39 = Asp в WT, Ala в D39A):"
grep -E "^(Coul-SR|LJ-SR):" analysis/interaction_energy.txt
rm -f rerun.trr
