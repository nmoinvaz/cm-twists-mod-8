# The C programs, built into build/. PARI from Homebrew by default; set PARI to another prefix.
PARI ?= $(shell brew --prefix pari 2>/dev/null)
CFLAGS ?= -O2 -Wall
OUT = ../../build

all: $(OUT)/law $(OUT)/lseries

$(OUT)/law: law.c
	mkdir -p $(OUT)
	$(CC) $(CFLAGS) -I$(PARI)/include -o $@ $< -L$(PARI)/lib -lpari -Wl,-rpath,$(PARI)/lib

$(OUT)/lseries: lseries.c
	mkdir -p $(OUT)
	$(CC) $(CFLAGS) -o $@ $< -lm
