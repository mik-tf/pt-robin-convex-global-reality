# Reproducible build and verification Makefile for:
# Strict Dirichlet Interlacing and Global Real Simplicity for 1D PT-Symmetric
# Robin Boxes with Even Convex Potentials

CC      := gcc
PYTHON  := python3
CFLAGS_BASE := -std=c99 -Wall -Wextra -Werror \
               -fno-fast-math -ffp-contract=off -frounding-math \
               -mno-fma -mno-80387 -fno-builtin -fno-math-errno

BIN_O0  := results/.cert_pt_robin_O0
BIN_O2  := results/.cert_pt_robin_O2
BIN_SAN := results/.cert_pt_robin_san

.PHONY: all build audit parity verify-sympy verify-mpmath verify-boundary figures check-sums verify clean

all: build audit parity

build: $(BIN_O0) $(BIN_O2) $(BIN_SAN)

$(BIN_O0): code/cert_pt_robin.c code/iv_pt_robin.h
	$(CC) $(CFLAGS_BASE) -O0 -o $@ code/cert_pt_robin.c

$(BIN_O2): code/cert_pt_robin.c code/iv_pt_robin.h
	$(CC) $(CFLAGS_BASE) -O2 -o $@ code/cert_pt_robin.c

$(BIN_SAN): code/cert_pt_robin.c code/iv_pt_robin.h
	$(CC) $(CFLAGS_BASE) -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o $@ code/cert_pt_robin.c

audit: build
	@set -e; \
	for b in $(BIN_O0) $(BIN_O2) $(BIN_SAN); do \
	  mnem=$$(objdump -d "$$b" | awk -F '\t' 'NF >= 3 { split($$3, a, /[[:space:]]+/); print a[1] }'); \
	  elf=$$(readelf -d "$$b"); \
	  ldout=$$(ldd "$$b"); \
	  fma=$$(printf '%s\n' "$$mnem" | grep -cE '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' || true); \
	  hws=$$(printf '%s\n' "$$mnem" | grep -cE '^v?sqrt(sd|ss|pd|ps)' || true); \
	  x87=$$(printf '%s\n' "$$mnem" | grep -vE '^fx(save|rstor)' | grep -cE '^(f|wait)' || true); \
	  libm_elf=$$(printf '%s\n' "$$elf" | grep -c 'libm' || true); \
	  libm_ldd=$$(printf '%s\n' "$$ldout" | grep -c 'libm' || true); \
	  echo "$$b: FMA=$$fma hwsqrt=$$hws x87=$$x87 libm_elf=$$libm_elf libm_ldd=$$libm_ldd"; \
	  test "$$fma" -eq 0; \
	  test "$$hws" -eq 0; \
	  test "$$x87" -eq 0; \
	  test "$$libm_elf" -eq 0; \
	  if [ "$$b" != "$(BIN_SAN)" ]; then test "$$libm_ldd" -eq 0; fi; \
	done

parity: build
	@set -e; \
	./$(BIN_O0) --self-test > results/.spot_O0.txt; \
	./$(BIN_O2) --self-test > results/c99_cert_O2.txt; \
	ASAN_OPTIONS=detect_leaks=0 ./$(BIN_SAN) --self-test > results/.spot_san.txt; \
	cmp results/.spot_O0.txt results/c99_cert_O2.txt; \
	cmp results/c99_cert_O2.txt results/.spot_san.txt; \
	sha256sum results/c99_cert_O2.txt; \
	rm -f results/.spot_O0.txt results/.spot_san.txt; \
	echo "PARITY -O0 == -O2 == UBSan+ASan: BYTE-IDENTICAL PASS"

verify-sympy:
	$(PYTHON) -B code/verify_pt_robin.py --sympy-only

verify-mpmath:
	$(PYTHON) -B code/verify_pt_robin.py

verify-boundary:
	$(PYTHON) -B code/verify_pt_robin.py --boundary-scan

figures:
	$(PYTHON) -B figures/make_figures.py

check-sums:
	cd results && sha256sum -c SHA256SUMS

verify:
	bash verify.sh

clean:
	rm -f $(BIN_O0) $(BIN_O2) $(BIN_SAN) results/.spot_O0.txt results/.spot_san.txt
