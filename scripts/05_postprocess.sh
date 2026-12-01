#!/usr/bin/env bash
# Убираем артефакты PBC: barnase в центре, barstar и вода собираются вокруг него.
# Центрируем по barnase (одна молекула, всегда целая), а не по Protein:
# две цепи могут оказаться в разных образах ячейки, и центр масс "Protein" будет ложным.
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
NDX="$SYSDIR/$SYS/setup/index.ndx"
cd "$SYSDIR/$SYS/rep$REP"

printf "Barnase\nSystem\n" | $GMX trjconv -s md.tpr -f md.xtc -n "$NDX" \
     -o md_center.xtc -center -pbc mol -ur compact
printf "Barnase\nSystem\n" | $GMX trjconv -s md.tpr -f md.xtc -n "$NDX" \
     -o md_start.gro -center -pbc mol -ur compact -dump 0

# Лёгкая траектория только белка с подгонкой по backbone (для VMD и GitHub)
printf "Backbone\nProtein\n" | $GMX trjconv -s md.tpr -f md_center.xtc -n "$NDX" \
     -o md_protein_fit.xtc -fit rot+trans
echo "Protein" | $GMX trjconv -s md.tpr -f md_center.xtc -n "$NDX" \
     -o md_protein_start.pdb -dump 0
