# Innovus reference and judge for the placer (Innovus 21.1, Stylus). Run from
# the P&R work directory of a flow that has saved floorplan.db:
#   PL_MODE=export|wl|td|eval PL_OUT=<dir> [PL_DEF=<placed def>] innovus -stylus -files ref.tcl
# Scan designs: PL_SCANDEF=<scan DEF> reads the chains. In wl/td mode Innovus then
# reorders them during placement. In eval mode, PL_ECO=<tcl> applies a scan
# reorder ECO (placer -scan_eco), or PL_REORDER=1 lets Innovus reorder the chains
# at the given placement; either way the netlist is written to <out>/eval.v.
# PL_CTS=1 (eval mode) then builds the clock tree with the course flow's CTS
# settings and reports hold on the scan-shift paths (ending at SI pins) and the
# functional paths (D pins), before and after the course flow's post-CTS
# optimization (opt_design -post_cts, then -hold). PL_HOLD2=1 adds a second
# hold pass that may overlap cells; PL_HOLD_ECO=1 then adds a hold buffer in
# front of each SI pin still failing (needs PL_HOLD2).
# PL_SAIF=<file> PL_SAIF_SCOPE=<tb/dut> (any mode): after the early global route,
# report power with that switching activity and the extracted wire RC
# (<out>/power_place.rpt; PL_POWER lines give the totals). PL_SAIF2=<file> also
# reports with a second activity file (power_place2.rpt), e.g. a held-out
# workload. With PL_CTS=1, power is reported again after CTS.
source ../../input/project_setup.tcl
source ../../code/tcl/adam_flow_procs.tcl
set_asap7_units
read_db ../output/dbs/floorplan.db
add_well_taps -cell $vars(cell,welltap) -cell_interval $vars(cell,welltap,gap) \
  -in_row_offset $vars(cell,welltap,offset) -start_row 1 -prefix WELLTAP -checker_board

set mode $env(PL_MODE)
set out  $env(PL_OUT)
file mkdir $out

set_db route_early_global_effort_level low
set_db route_early_global_top_routing_layer $iv::data_top_routing_layer
set_db route_early_global_bottom_routing_layer $iv::data_bottom_routing_layer
reset_db -category place
set_db place_global_cong_effort high
set_db place_global_place_io_pins 0
set_db place_global_ignore_scan true
set_db place_detail_swap_eeq_cells 0

if {$mode == "export"} {
  write_def -netlist $out/floorplan.def
  exit
}
set t0 [clock milliseconds]
if {$mode == "wl" || $mode == "td"} {
  if {[info exists env(PL_SCANDEF)]} {
    read_def $env(PL_SCANDEF)
    set_db place_global_reorder_scan true
  }
  if {$mode == "wl"} {
    eval_legacy {setPlaceMode -timingDriven false}
  } else {
    set_db place_global_timing_effort medium
  }
  place_design -no_pre_place_opt
  puts "PL_RUNTIME_MS [expr {[clock milliseconds] - $t0}]"
  write_def $out/placed.def
} elseif {$mode == "eval"} {
  read_def $env(PL_DEF)
  if {[info exists env(PL_SCANDEF)]} {
    read_def $env(PL_SCANDEF)
    if {[info exists env(PL_ECO)]} {
      source $env(PL_ECO)
    } elseif {[info exists env(PL_REORDER)]} {
      reorder_scan
    }
    report_scan_chain > $out/scan_chains.rpt
    write_netlist $out/eval.v
  }
}
check_place $out/check_place.rpt
route_early_global
report_congestion -hotspot > $out/congestion.rpt
report_route -summary > $out/route_summary.rpt
time_design -pre_cts -report_prefix pl -report_dir $out/timing
write_parasitics -spef_file $out/pl.spef
report_timing -max_paths 5 > $out/worst_paths.rpt
write_sdf -view av_normal_max $out/pl.sdf

proc pl_power {out tag} {
  report_power -out_file $out/power_$tag.rpt
  set f [open $out/power_$tag.rpt]
  foreach line [split [read $f] "\n"] {
    if {[regexp {^Total (Internal|Switching|Leakage) Power:\s+(\S+)} $line -> kind v]} {
      puts "PL_POWER $tag $kind $v"
    }
  }
  close $f
}
if {[info exists env(PL_SAIF)]} {
  if {[info exists env(PL_SAIF2)]} {
    read_activity_file -format SAIF -scope $env(PL_SAIF_SCOPE) $env(PL_SAIF2)
    pl_power $out place2
  }
  read_activity_file -format SAIF -scope $env(PL_SAIF_SCOPE) $env(PL_SAIF)
  pl_power $out place
}

proc pl_hold {out tag} {
  # worst early slack per endpoint, scan inputs vs data inputs
  foreach {kind pin} {si SI d D} {
    set paths [report_timing -early -collection -max_paths 100000 -nworst 1 \
                 -to [get_pins -hierarchical */$pin]]
    set n 0; set viol 0; set wns 1e9; set tns 0.0
    foreach_in_collection p $paths {
      set s [get_property $p slack]
      if {$s == "" || $s == "INFINITY"} continue
      incr n
      if {$s < $wns} {set wns $s}
      if {$s < 0} {incr viol; set tns [expr {$tns + $s}]}
    }
    puts "PL_HOLD $tag $kind endpoints $n violating $viol wns $wns tns $tns"
  }
  report_timing -early -max_paths 20 -to [get_pins -hierarchical */SI] > $out/hold_si_$tag.rpt
}
if {[info exists env(PL_CTS)] && $mode == "eval"} {
  set_db timing_analysis_type ocv
  set_db timing_analysis_cppr both
  set_db cts_buffer_cells $vars(cell,clk_bufs)
  set_db cts_inverter_cells $vars(cell,clk_invs)
  set_db cts_use_inverters true
  set_db cts_target_max_transition_time 100ps
  set_db cts_target_skew 100ps
  set_db cts_max_fanout $iv::clk_maxfanout
  set_db cts_target_max_capacitance $iv::clk_maxcap
  create_clock_tree_spec -views { av_normal_typ } -keep_all_sdc_clocks -out_file $out/cts_spec.tcl
  source $out/cts_spec.tcl
  ccopt_design -report_dir $out/ccopt
  time_design -post_cts -hold -report_prefix cts -report_dir $out/timing_cts
  pl_hold $out cts
  set n0 [llength [get_db insts]]
  # the course flow's post-CTS optimization: setup, then hold
  set_db opt_fix_hold_allow_overlap auto
  set_db opt_fix_hold_allow_resize true
  set_db opt_fix_hold_allow_setup_tns_degradation true
  set_db opt_move_insts true
  set_db opt_setup_target_slack $iv::setup_target_slack
  set_db opt_hold_target_slack $iv::hold_target_slack
  set_db opt_fix_hold_ignore_path_groups {in2out}
  opt_design -post_cts
  set_db opt_fix_hold_slack_threshold -0.3
  opt_design -post_cts -hold
  puts "PL_HOLD_FIX added_insts [expr {[llength [get_db insts]] - $n0}]"
  pl_hold $out holdfix
  if {[info exists env(PL_HOLD2)]} {
    # a second hold pass that may overlap cells, then legalize
    set n1 [llength [get_db insts]]
    set_db opt_fix_hold_allow_overlap true
    opt_design -post_cts -hold
    puts "PL_HOLD_FIX2 added_insts [expr {[llength [get_db insts]] - $n1}]"
    check_place $out/check_place_hold2.rpt
    pl_hold $out hold2
  }
  if {[info exists env(PL_HOLD_ECO)]} {
    # manual ECO for scan-shift hold paths the optimizer leaves: a hold buffer
    # in front of each failing SI pin, legalize, re-time; up to 3 rounds
    set added 0
    set prev hold2
    for {set r 1} {$r <= 3} {incr r} {
      set f [open $out/hold_si_$prev.rpt]
      set pins {}
      foreach line [split [read $f] "\n"] {
        if {[regexp {VIOLATED .* Pin (\S+)/CLK->SI} $line -> inst]} { lappend pins $inst/SI }
      }
      close $f
      if {![llength $pins]} break
      foreach pin $pins {
        eco_add_repeater -pins $pin -cells HB2xp67_ASAP7_75t_R
        incr added
      }
      place_detail
      pl_hold $out eco$r
      set prev eco$r
    }
    puts "PL_HOLD_ECO buffers $added"
    check_place $out/check_place_eco.rpt
    time_design -post_cts -report_prefix eco -report_dir $out/timing_eco
  }
  time_design -post_cts -report_prefix holdfix -report_dir $out/timing_holdfix
  report_skew_groups -out_file $out/skew_groups.rpt
  if {[info exists env(PL_SAIF)]} { pl_power $out cts }
}
exit
