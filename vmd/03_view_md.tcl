# Шаг 6. Просмотр траектории: интерфейс, водородные связи, вода у позиции 39.
# Запуск из корня репозитория:
#   vmd -e vmd/03_view_md.tcl -args systems/WT/rep1
#   vmd -e vmd/03_view_md.tcl -args systems/D39A/rep1 5     (каждый 5-й кадр)

source [file join [file dirname [info script]] view.tcl]

set run  [expr {[llength $argv] > 0 ? [lindex $argv 0] : "systems/WT/rep1"}]
set step [expr {[llength $argv] > 1 ? [lindex $argv 1] : 1}]
set traj "$run/md_center.xtc"
if {![file exists $traj]} { set traj "$run/md_center_lite.xtc" }

mol new $run/md_start.gro type gro waitfor all
mol addfile $traj type xtc step $step waitfor all
animate delete beg 0 end 0           ;# первый кадр из .gro дублирует первый кадр .xtc
set m [molinfo top]
mol rename $m [file tail [file dirname $run]]/[file tail $run]

# В .gro нет букв цепей, а после trjconv barstar может называться B, а не D.
# Поэтому цепи определяются по связности: fragment 0 = barnase, fragment 1 = barstar.
atomselect macro barnase {protein and fragment 0}
atomselect macro barstar {protein and fragment 1}
atomselect macro pocket39 {(barstar and resid 39 and name CA CB) or (barnase and resid 27 83 87 102 and sidechain)}

# Выравнивание всех кадров по backbone barnase (только для удобства просмотра)
set ref [atomselect $m "barnase and backbone" frame 0]
set cur [atomselect $m "barnase and backbone"]
set all [atomselect $m all]
set nf [molinfo $m get numframes]
for {set i 0} {$i < $nf} {incr i} {
    $cur frame $i; $all frame $i
    $all move [measure fit $cur $ref]
}
$ref delete; $cur delete; $all delete
puts "\nЗагружено $nf кадров из $traj"

mol delrep 0 $m
# barnase полупрозрачный: карман позиции 39 лежит внутри его петель
foreach {sel color mat} {barnase 0 Transparent barstar 1 AOChalky} {
    mol representation NewCartoon
    mol color ColorID $color
    mol selection $sel
    mol material $mat
    mol addrep $m
}
mol representation Licorice 0.25 12 12
mol color Name
mol selection "((barstar and resid 39) or (barnase and resid 27 83 87 102)) and not (hydrogen and within 1.2 of carbon)"
mol material Opaque
mol addrep $m
set r_water [molinfo $m get numreps]
mol representation Licorice 0.15 12 12
mol color Name
mol selection "water and same residue as within 4.0 of pocket39"
mol addrep $m
mol selupdate $r_water $m on
set r_hb [molinfo $m get numreps]
mol representation HBonds 3.5 30 4
mol color ColorID 4
mol selection "(barstar and resid 39) or (barnase and resid 27 83 87 102) or (water and same residue as within 4.0 of pocket39)"
mol addrep $m
mol selupdate $r_hb $m on

# Расстояния, которые обновляются в каждом кадре (Graphics > Labels > Graph)
foreach {res atom} {83 CZ 87 CZ 102 CE1} {
    set i [[atomselect $m "barstar and resid 39 and name CB"] get index]
    set j [[atomselect $m "barnase and resid $res and name $atom"] get index]
    label add Bonds $m/$i $m/$j
}
view_interface $m barnase barstar "barstar and resid 39"

# Число молекул воды у позиции 39 в каждом кадре
proc count_pocket_water {{cut 4.0} {out ""}} {
    set m [molinfo top]
    set sel [atomselect $m "water and name OW and within $cut of pocket39"]
    set counts {}
    for {set i 0} {$i < [molinfo $m get numframes]} {incr i} {
        $sel frame $i; $sel update
        lappend counts [$sel num]
    }
    $sel delete
    set mean [expr {[tcl::mathop::+ {*}$counts] / double([llength $counts])}]
    puts [format "Вода у позиции 39 (OW < %.1f Å): среднее %.1f, мин %d, макс %d (%d кадров)" \
          $cut $mean [tcl::mathfunc::min {*}$counts] [tcl::mathfunc::max {*}$counts] [llength $counts]]
    if {$out ne ""} {
        set fh [open $out w]
        set i 0
        foreach c $counts { puts $fh "$i $c"; incr i }
        close $fh
        puts "Записано $out"
    }
}
puts "Жёлтые пунктиры - водородные связи (включая мостики через воду)."
puts "Подсчёт воды у позиции 39:  count_pocket_water 4.0 water_[file tail [file dirname $run]].dat"
