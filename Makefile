# Build and run the simulations of the canary song motor gestures.
# Requires: gcc, make (C99). Python 3 + numpy + matplotlib only for figures.
CC     ?= gcc
CFLAGS ?= -O2 -w
TYPES   = p0 p1 p2 pulsatile

all: $(foreach t,$(TYPES),bin/integral_$(t) bin/fona_$(t))

bin/%: src/%.c src/rk4.c
	@mkdir -p bin
	$(CC) $(CFLAGS) -o $@ $< -lm

# Stage 1 (neural model) then stage 2 (syrinx + vocal tract); run inside output/
run: all
	@mkdir -p output
	@for t in $(TYPES); do \
	  echo "== $$t"; (cd output && ../bin/integral_$$t && ../bin/fona_$$t); \
	done

check: run
	cd output && sha256sum -c ../checksums.sha256

figures: run
	python3 scripts/make_figures.py output figures

clean:
	rm -rf bin output
.PHONY: all run check figures clean
