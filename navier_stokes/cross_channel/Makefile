# Cross channel (ParMooN Example_TimeNSE2D 39): figures from runs/std and the setup document.
#   make figures   fig/cc_*: run std (sketch times, T = 2); fig/long/cc_*: run long (switch on
#                  [10, 13], T = 20) with the mirror check cc_mirror.pdf;
#                  fig/a8/cc_*: run a8 (arms of length 8, switch on [10, 13], T = 30)
#   make pdf       compile cross_channel_setup.tex
PY = python3
all: figures pdf
figures:
	$(PY) scripts/cross_channel_figures.py runs/std fig --times 0.25 0.5 1.0 1.5 2.0
	$(PY) scripts/cross_channel_figures.py runs/long fig/long --times 5 10 11.5 13 20 \
	  --ramp 1 --switch 10 13 --out_dt 0.5 --mirror
	$(PY) scripts/cross_channel_figures.py runs/a8 fig/a8 --times 5 10 11.5 13 20 30 \
	  --ramp 1 --switch 10 13 --out_dt 0.5 --mirror --zoom 4
pdf:
	pdflatex -interaction=nonstopmode cross_channel_setup.tex >/dev/null
	pdflatex -interaction=nonstopmode cross_channel_setup.tex | grep -E "Output|Error" || true
clean:
	rm -f *.aux *.log *.out
.PHONY: all figures pdf clean
