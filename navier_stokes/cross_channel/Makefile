# Cross channel (ParMooN Example_TimeNSE2D 39): figures from runs/std and the setup document.
#   make figures   fig/cc_*: run std (sketch times, T = 2); fig/long/cc_*: run long (switch on
#                  [10, 13], T = 20) with the mirror check cc_mirror.pdf
#   make pdf       compile cross_channel_setup.tex
PY = python3
all: figures pdf
figures:
	$(PY) scripts/cross_channel_figures.py runs/std fig --times 0.25 0.5 1.0 1.5 2.0
	$(PY) scripts/cross_channel_figures.py runs/long fig/long --times 5 10 11.5 13 20 \
	  --ramp 1 --switch 10 13 --out_dt 0.5 --mirror
pdf:
	pdflatex -interaction=nonstopmode cross_channel_setup.tex >/dev/null
	pdflatex -interaction=nonstopmode cross_channel_setup.tex | grep -E "Output|Error" || true
clean:
	rm -f *.aux *.log *.out
.PHONY: all figures pdf clean
