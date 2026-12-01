#!/usr/bin/env bash
# NVT + NPT для одной реплики. Реплики отличаются только начальными скоростями.
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
SETUP="$SYSDIR/$SYS/setup"
mkdir -p "$SYSDIR/$SYS/rep$REP" && cd "$SYSDIR/$SYS/rep$REP"

SEED=$((1000 * REP + 7))
sed "s/^gen-seed .*/gen-seed                = $SEED/" "$MDP/nvt.mdp" > nvt.mdp

$GMX grompp -f nvt.mdp -c "$SETUP/em.gro" -r "$SETUP/em.gro" -p "$SETUP/topol.top" \
     -n "$SETUP/index.ndx" -o nvt.tpr
$GMX mdrun -deffnm nvt $MDRUN_FLAGS

$GMX grompp -f "$MDP/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p "$SETUP/topol.top" \
     -n "$SETUP/index.ndx" -o npt.tpr
$GMX mdrun -deffnm npt $MDRUN_FLAGS
