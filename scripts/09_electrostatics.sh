#!/usr/bin/env bash
# Электростатический потенциал barnase и barstar (PDB2PQR + APBS) при заданной
# ионной силе и диэлектрической проницаемости растворителя.
#   bash scripts/09_electrostatics.sh                     # 0.15 M, eps = 78.54
#   SALT=0.01 bash scripts/09_electrostatics.sh           # разбавленный буфер
#   SDIE=10   bash scripts/09_electrostatics.sh           # «плохой» растворитель
# Результат каждого запуска лежит в своей папке: electrostatics/I<соль>_eps<sdie>/
# Белки считаются по отдельности, но в геометрии комплекса.
# Нелинейное уравнение Пуассона-Больцмана; eps белка = 2.
source "$(dirname "$0")/config.sh"
SDIE="${SDIE:-78.54}"
TAG="I${SALT}_eps${SDIE}"
OUT="$REPO/electrostatics/$TAG"
mkdir -p "$OUT" && cd "$OUT"

split_chain() {  # $1 = PDB, $2 = цепь, $3 = выходной файл
  awk -v c="$2" '/^ATOM/ && substr($0,22,1)==c {print} END {print "END"}' "$1" > "$3"
}
split_chain "$REPO/structures/complex_wt.pdb"   A barnase.pdb
split_chain "$REPO/structures/complex_wt.pdb"   D barstar_wt.pdb
split_chain "$REPO/structures/complex_d39a.pdb" D barstar_d39a.pdb

for p in barnase barstar_wt barstar_d39a; do
  # Протонирование берётся из имён остатков (HIE/HID/HIP), как и в MD
  pdb2pqr --ff=AMBER --ffout=AMBER --keep-chain $p.pdb $p.pqr > $p.pdb2pqr.log 2>&1
  cat > $p.in << APBS
read
    mol pqr $p.pqr
end
elec name $p
    mg-auto
    dime 129 129 129
    cglen 160 160 160
    fglen 100 100 100
    cgcent mol 1
    fgcent mol 1
    mol 1
    npbe
    bcfl sdh
    ion charge  1 conc $SALT radius 2.0
    ion charge -1 conc $SALT radius 1.8
    pdie 2.0
    sdie $SDIE
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    calcenergy no
    calcforce no
    write pot dx $p
    write smol dx ${p}_solvent
end
quit
APBS
  apbs --output-file=$p.apbs.log $p.in > /dev/null 2>&1
  # Внутри белка потенциал обнуляется, чтобы изоповерхности показывали только растворитель
  python3 - "$p" << 'PY'
import sys
from gridData import Grid
p = sys.argv[1]
(Grid(f"{p}.dx") * Grid(f"{p}_solvent.dx")).export(f"{p}_masked.dx", type="double")
PY
  q=$(awk '/^ATOM/ {s += substr($0,55,8)} END {printf "%+.1f", s}' $p.pqr)
  echo "$p: заряд $q e -> $TAG/${p}_masked.dx"
done

# PROPKA: какое протонирование His102 предсказывает эмпирическая модель
# (для сравнения с протонированием, заданным в MD)
if [[ ! -f "$REPO/electrostatics/propka_his102.txt" ]]; then
  cd "$REPO/electrostatics"
  sed 's/HI[EP]/HIS/' "$REPO/structures/complex_wt.pdb" > propka_complex.pdb
  awk '/^ATOM/ && substr($0,22,1)=="A" {print} END {print "END"}' propka_complex.pdb > propka_barnase.pdb
  for s in complex barnase; do
    pdb2pqr --ff=AMBER --titration-state-method=propka --with-ph=7.0 \
            propka_$s.pdb propka_$s.pqr > /dev/null 2>&1 || true
  done
  {
    echo "pKa His102 barnase по PROPKA (модельное значение 6.5):"
    echo "  в комплексе:   $(grep -E '^ +HIS +102 A' propka_complex.log | tail -n 1 | awk '{print $4}')"
    echo "  свободный:     $(grep -E '^ +HIS +102 A' propka_barnase.log | tail -n 1 | awk '{print $4}')"
  } > propka_his102.txt
fi
cat "$REPO/electrostatics/propka_his102.txt"
