CFLAGS = -O2 -std=c11 -Wall -Wextra
MPIROOT ?= /tmp/mpi-root

ifneq ($(shell command -v mpicc 2>/dev/null),)
CC = mpicc
LDFLAGS = -lm
else
CC = gcc
CFLAGS += -I$(MPIROOT)/usr/lib/x86_64-linux-gnu/openmpi/include
LDFLAGS = -L$(MPIROOT)/usr/lib/x86_64-linux-gnu/openmpi/lib -lmpi -lm \
	-Wl,-rpath,$(MPIROOT)/usr/lib/x86_64-linux-gnu/openmpi/lib \
	-Wl,-rpath,$(MPIROOT)/usr/lib/x86_64-linux-gnu
endif

.PHONY: all clean

all: nbody gen_input

nbody: nbody.c
	$(CC) $(CFLAGS) -o nbody nbody.c $(LDFLAGS)

gen_input: gen_input.c
	gcc $(CFLAGS) -o gen_input gen_input.c

clean:
	rm -f nbody gen_input
