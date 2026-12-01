# Шаг 1. Знакомство со структурой 1BRS.
# Запуск из корня репозитория:  vmd -e vmd/01_explore_1brs.tcl
# или в VMD: Extensions > Tk Console, затем  cd <путь к репозиторию>; source vmd/01_explore_1brs.tcl

source [file join [file dirname [info script]] view.tcl]

if {[file exists structures/1brs.pdb]} {
    mol new structures/1brs.pdb waitfor all
} else {
    mol pdbload 1brs          ;# скачивание с RCSB
}
set m [molinfo top]
mol delrep 0 $m

puts "\n=== Что лежит в файле"
foreach ch [lsort -unique [[atomselect $m "all"] get chain]] {
    set ca [atomselect $m "chain $ch and protein and name CA"]
    set w  [atomselect $m "chain $ch and water"]
    puts [format "  цепь %s: %3d остатков белка, %3d молекул воды" $ch [$ca num] [$w num]]
    $ca delete; $w delete
}
puts "  В асимметричной ячейке три комплекса: A-D, B-E, C-F. Берём A (barnase) + D (barstar)."

puts "\n=== Пропуски в нумерации (неразрешённые в кристалле участки)"
foreach ch {A D} {
    set s [atomselect $m "chain $ch and protein and name CA"]
    set ids [lsort -integer -unique [$s get resid]]
    $s delete
    puts "  цепь $ch: остатки [lindex $ids 0]-[lindex $ids end]"
    set prev ""
    foreach r $ids {
        if {$prev ne "" && $r != $prev + 1} {
            puts "  цепь $ch: ПРОПУЩЕНЫ остатки [expr {$prev + 1}]-[expr {$r - 1}]"
        }
        set prev $r
    }
}
puts "  Внутренние пропуски нужно достроить до MD (это делает scripts/00_prepare_structure.sh)."

# Пара цепей A+D без воды: для знакомства (для MD берём structures/complex_wt.pdb)
set ad [atomselect $m {protein and (chain A D) and (altloc '' or altloc A)}]
$ad writepdb structures/my_AD.pdb
puts "\nЗаписано structures/my_AD.pdb: [$ad num] атомов"
$ad delete

puts "\n=== Окружение Asp39 barstar"
set nbr [atomselect $m "chain A and protein and same residue as within 4.0 of (chain D and resid 39 and sidechain)"]
set seen {}
foreach rn [$nbr get resname] ri [$nbr get resid] {
    if {[lsearch -exact $seen "$rn$ri"] < 0} { lappend seen "$rn$ri" }
}
$nbr delete
puts "  остатки barnase в пределах 4 Å от боковой цепи D39: $seen"

# Полярные контакты карбоксилата D39 (N/O на расстоянии < 3.5 Å) -> метки расстояний
set od  [atomselect $m "chain D and resid 39 and name OD1 OD2"]
set pol [atomselect $m {chain A and protein and (name "N.*" or name "O.*")}]
lassign [measure contacts 3.5 $od $pol] i1 i2
puts "  контакты O(D39) ... N/O(barnase) < 3.5 Å:"
foreach a $i1 b $i2 {
    set A [atomselect $m "index $a"]; set B [atomselect $m "index $b"]
    set d [veclength [vecsub [lindex [$A get {x y z}] 0] [lindex [$B get {x y z}] 0]]]
    puts [format "    D39 %-3s ... %s%d %-3s  %.2f Å" [lindex [$A get name] 0] [lindex [$B get resname] 0] [lindex [$B get resid] 0] [lindex [$B get name] 0] $d]
    label add Bonds $m/$a $m/$b
    $A delete; $B delete
}
set wat [atomselect $m "water and within 3.5 of (chain D and resid 39 and name OD1 OD2)"]
puts "  кристаллографических молекул воды < 3.5 Å от карбоксилата D39: [$wat num]"
$wat delete; $od delete; $pol delete

puts "\n=== Атомы азота кольца His102 barnase и их партнёры в barstar (< 3.5 Å)"
set hispol [atomselect $m {chain D and (name "N.*" or name "O.*")}]
foreach n {ND1 NE2} {
    set hn [atomselect $m "chain A and resid 102 and name $n and (altloc '' or altloc A)"]
    lassign [measure contacts 3.5 $hn $hispol] i1 i2
    if {[llength $i1] == 0} { puts "  His102 $n: партнёров нет" }
    foreach a $i1 b $i2 {
        set A [atomselect $m "index $a"]; set B [atomselect $m "index $b"]
        set d [veclength [vecsub [lindex [$A get {x y z}] 0] [lindex [$B get {x y z}] 0]]]
        puts [format "  His102 %-3s ... %s%d %-3s  %.2f Å" $n [lindex [$B get resname] 0] \
              [lindex [$B get resid] 0] [lindex [$B get name] 0] $d]
        label add Bonds $m/$a $m/$b
        $A delete; $B delete
    }
    $hn delete
}
$hispol delete
puts "  Атом N остова - донор водорода (N-H), атомы O - акцепторы."

# Изображения
foreach {sel color} {"chain A and protein" 0 "chain D and protein" 1} {
    mol representation NewCartoon
    mol color ColorID $color
    mol selection $sel
    mol material AOChalky
    mol addrep $m
}
mol representation Licorice 0.3 12 12
mol color Name
mol selection "chain D and resid 39"
mol addrep $m
mol representation Licorice 0.2 12 12
mol selection "(chain A and protein and same residue as within 4.0 of (chain D and resid 39 and sidechain)) or (chain D and resid 31)"
mol addrep $m
mol representation VDW 0.6 12
mol color ColorID 8
mol selection "water and within 3.5 of (chain D and resid 39 and name OD1 OD2)"
mol addrep $m
view_interface $m "chain A and protein" "chain D and protein" "chain D and resid 39"
puts "\nСиний - barnase (A), красный - barstar (D); палочки - D39 и его окружение, белые шарики - кристаллографическая вода."
