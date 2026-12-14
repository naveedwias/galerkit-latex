# Two-inlet example (ParMooN Example_TimeNSE2D 38): figures from runs/ and the report.
#   make figures   all figures used by two_inlets_report.tex
#   make pdf       compile the report
# Needs python3 with numpy and matplotlib, and pdflatex.
PY = python3
FIG = fig

all: figures pdf

figures: report-figures mesh-figures flow-figures

report-figures:
	$(PY) scripts/two_inlets_report_figures.py --std runs/std --old runs/old --lim runs/lim \
	  --bstart runs/bstart --out $(FIG)

mesh-figures:
	$(PY) scripts/two_inlets_mesh_figures.py $(FIG)/fig_mesh_std.pdf runs/std 0 1 4 7 11 14
	$(PY) scripts/two_inlets_mesh_figures.py $(FIG)/fig_mesh_bstart.pdf runs/bstart 4 10 14 17 20

flow-figures:
	$(PY) scripts/two_inlets_flow_figures.py flow_standard.png \
	  runs/std/vtk/tnse_two_inlets16.vtk "t=4 (phase A)" runs/std/vtk/tnse_two_inlets28.vtk "t=7 (during the switch)" \
	  runs/std/vtk/tnse_two_inlets44.vtk "t=11 (phase B)" runs/std/vtk/tnse_two_inlets56.vtk "t=14 (end)"
	$(PY) scripts/two_inlets_flow_figures.py inletB_from_start_flow.png \
	  runs/bstart/vtk/tnse_two_inlets8.vtk "inlet B from t=0, t=2" runs/bstart/vtk/tnse_two_inlets16.vtk "inlet B from t=0, t=4" \
	  runs/bstart/vtk/tnse_two_inlets24.vtk "inlet B from t=0, t=6" runs/bstart/vtk/tnse_two_inlets32.vtk "inlet B from t=0, t=8" \
	  runs/std/vtk/tnse_two_inlets48.vtk "standard run, t=12 (phase B)"
	$(PY) scripts/two_inlets_flow_figures.py inletB_from_start_flow_late.png \
	  runs/bstart/vtk/tnse_two_inlets40.vtk "t=10" runs/bstart/vtk/tnse_two_inlets56.vtk "t=14" \
	  runs/bstart/vtk/tnse_two_inlets68.vtk "t=17" runs/bstart/vtk/tnse_two_inlets80.vtk "t=20"

pdf:
	pdflatex -interaction=nonstopmode two_inlets_report.tex >/dev/null
	pdflatex -interaction=nonstopmode two_inlets_report.tex | grep -E "Output|Error" || true

clean:
	rm -f *.aux *.log *.out

.PHONY: all figures report-figures mesh-figures flow-figures pdf clean
