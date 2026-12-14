"""Writes the DREAMPlace config for one ISPD 2015 design: the authors' config from
DREAMPlace's test/ispd2015/lefdef with the contest density limit as target density,
CPU instead of GPU, a thread count, and DREAMPlace's own detailed placer (ABCDPlace)
instead of the NTUPlace3 binary, which DREAMPlace does not ship.
   python3 dp_config.py <design> <limit> <threads> <bench dir> <out dir> <out.json>"""
import json, sys
d, lim, threads, b, o, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), *sys.argv[4:7]
c = json.load(open(f"/src/test/ispd2015/lefdef/{d}.json"))
c["lef_input"] = [f"{b}/{d}/tech.lef", f"{b}/{d}/cells.lef"]
c["def_input"] = f"{b}/{d}/floorplan.def"
c["verilog_input"] = f"{b}/{d}/design.v"
c["target_density"] = lim
c["gpu"] = 0
c["num_threads"] = threads
c["detailed_place_engine"] = ""
c.pop("detailed_place_command", None)
c["result_dir"] = f"{o}/{d}"
c["plot_flag"] = 0
json.dump(c, open(out, "w"), indent=1)
