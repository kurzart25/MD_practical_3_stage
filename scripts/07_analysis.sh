#!/usr/bin/env bash
# Сравнительный анализ одной реплики стандартными утилитами GROMACS.
# Первые SKIP пс production исключаются из RMSF и средних (по умолчанию 500 пс).
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1; REP=${2:-1}
SKIP=${SKIP:-500}
NDX="$SYSDIR/$SYS/setup/index.ndx"
cd "$SYSDIR/$SYS/rep$REP" && mkdir -p analysis
T=$(pick_traj); A=analysis
TEND=$($GMX check -f "$T" 2>&1 | tr '\r' '\n' | awk '/^Last frame/ {print int($NF)}')
echo "Траектория: $T, последний кадр: ${TEND:-?} пс"
if [[ -n "$TEND" && "$SKIP" -ge "$TEND" ]]; then
  echo "ВНИМАНИЕ: траектория короче SKIP=$SKIP пс, RMSF считается по всей траектории"
  SKIP=0
fi

# RMSD комплекса по backbone
printf "Backbone\nBackbone\n" | $GMX rms -s md.tpr -f $T -n $NDX -o $A/rmsd_complex.xvg -tu ns
# RMSD barstar после подгонки по barnase: показывает смещение партнёра в интерфейсе
printf "Barnase_BB\nBarstar_BB\n" | $GMX rms -s md.tpr -f $T -n $NDX -o $A/rmsd_barstar_on_barnase.xvg -tu ns

# RMSF по C-alpha, отдельно для каждой цепи (нумерация остатков у цепей пересекается)
echo "Barnase_CA" | $GMX rmsf -s md.tpr -f $T -n $NDX -o $A/rmsf_barnase.xvg -res -b $SKIP
echo "Barstar_CA" | $GMX rmsf -s md.tpr -f $T -n $NDX -o $A/rmsf_barstar.xvg -res -b $SKIP

# Межбелковые водородные связи (gmx hbond, GROMACS 2023+)
$GMX hbond -s md.tpr -f $T -n $NDX -r Barnase -t Barstar -num $A/hbnum.xvg -tu ns

# Контакты тяжёлых атомов < 0.45 нм между цепями
printf "Barnase_heavy\nBarstar_heavy\n" | $GMX mindist -s md.tpr -f $T -n $NDX \
     -on $A/contacts.xvg -od $A/mindist.xvg -d 0.45 -tu ns

# Расстояния в интерфейсе: от CB остатка 39 barstar (есть и у Asp, и у Ala)
# до заряженных групп barnase; E76(bs)-R59(bn) - контрольная пара вдали от мутации
$GMX distance -s md.tpr -f $T -n $NDX -tu ns -oall $A/distances.xvg \
  -select 'group "Pos39_CB" plus (molindex 1 and resnr 83 and name CZ)' \
          'group "Pos39_CB" plus (molindex 1 and resnr 87 and name CZ)' \
          'group "Pos39_CB" plus (molindex 1 and resnr 102 and name CE1)' \
          'group "Pos39_CB" plus (molindex 1 and resnr 27 and name NZ)' \
          '(molindex 2 and resnr 76 and name CD) plus (molindex 1 and resnr 59 and name CZ)'

# Гидратация: число молекул воды (атомы OW) в пределах 0.4 нм от "кармана" позиции 39
$GMX select -s md.tpr -f $T -n $NDX -tu ns -os $A/water_pocket.xvg \
  -select '"Water_pocket" resname SOL and name OW and within 0.4 of group "Pocket"'

echo "Готово: $SYSDIR/$SYS/rep$REP/$A"
