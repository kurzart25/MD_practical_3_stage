#!/usr/bin/env bash
# Production MD. Продолжение прерванного расчёта: просто запустить ещё раз (-cpi).
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
SETUP="$SYSDIR/$SYS/setup"
cd "$SYSDIR/$SYS/rep$REP"

[[ -f md.tpr ]] || $GMX grompp -f "$MDP/md.mdp" -c npt.gro -t npt.cpt -p "$SETUP/topol.top" \
     -n "$SETUP/index.ndx" -o md.tpr
$GMX mdrun -deffnm md -cpi md.cpt $MDRUN_FLAGS
