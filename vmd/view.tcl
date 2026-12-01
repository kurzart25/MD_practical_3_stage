# Общие настройки вида для скриптов vmd/0*.tcl (подключаются через source).

display projection Orthographic
display depthcue off
axes location Off

# Интерфейс сбоку: barnase слева, barstar справа, в центре экрана и крупно - center.
#   view_interface $m "chain A" "chain D" "chain D and resid 39" 2.5
proc view_interface {m bn bs center {zoom 2.5}} {
    display resetview
    set a [atomselect $m $bn]; set b [atomselect $m $bs]; set c [atomselect $m $center]
    set R [transvecinv [vecsub [measure center $b] [measure center $a]]]   ;# barnase -> barstar вдоль x
    set cen [measure center $c]
    $a delete; $b delete; $c delete
    foreach mm [molinfo list] {
        molinfo $mm set center [list $cen]
        molinfo $mm set rotate_matrix [list $R]
    }
    scale by $zoom
}

# «Раскрытая книга»: две молекулы рядом, поверхностью связывания к зрителю.
# Работает для молекул, лежащих в геометрии комплекса.
#   open_book $m_barnase $m_barstar
proc open_book {ma mb {gap 0.75}} {
    display resetview
    set ca [measure center [atomselect $ma all]]
    set cb [measure center [atomselect $mb all]]
    set v [vecsub $cb $ca]
    set toviewer [transaxis y -90]              ;# ось x -> на зрителя (z)
    set Ra [transmult $toviewer [transvecinv $v]]
    set Rb [transmult $toviewer [transvecinv [vecinvert $v]]]
    foreach mm [molinfo list] {
        # молекулы в той же геометрии, что и barnase, поворачиваются вместе с ним,
        # в геометрии barstar - вместе с barstar
        set c [measure center [atomselect $mm all]]
        if {[veclength [vecsub $c $ca]] < [veclength [vecsub $c $cb]]} {
            lassign [list $ca $Ra [expr {-$gap}]] cen R dx
        } else {
            lassign [list $cb $Rb $gap] cen R dx
        }
        molinfo $mm set center [list $cen]
        molinfo $mm set rotate_matrix [list $R]
        molinfo $mm set global_matrix [list [transoffset [list $dx 0 0]]]
    }
    scale by 0.8
}
