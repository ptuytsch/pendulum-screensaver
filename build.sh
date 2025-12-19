#!/bin/bash

set -ex



# C_FLAGS="-Wall -Wextra -lraylib -lGL -lm -lpthread -ldl -lrt -lX11"
LIB_FLAGS="$(pkg-config --libs --cflags raylib)"
C_FLAGS="-Wall -Wextra -O3 $LIB_FLAGS"
# C_FLAGS="-Wall -Wextra -O3 -lraylib -lGL -lm -lpthread -ldl -lrt -lX11 -I/usr/local/include -L/usr/local/lib"
CC="gcc"

OUTPUT="pendulum"


$CC ./main.c $C_FLAGS -o $OUTPUT
