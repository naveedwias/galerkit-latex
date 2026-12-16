# Cross channel (ParMooN Example_TimeNSE2D 39): figures from runs/std and the setup document.
#   make figures   fig/cc_qoi.pdf, fig/cc_flow.png, fig/cc_mesh.pdf, fig/cc_numbers.txt
#   make pdf       compile cross_channel_setup.tex
PY = python3
all: figures pdf
figures:
	$(PY) scripts/cross_channel_figures.py runs/std fig --times 0.25 0.5 1.0 1.5 2.0
pdf:
	pdflatex -interaction=nonstopmode cross_channel_setup.tex >/dev/null
	pdflatex -interaction=nonstopmode cross_channel_setup.tex | grep -E "Output|Error" || true
clean:
	rm -f *.aux *.log *.out
.PHONY: all figures pdf clean
