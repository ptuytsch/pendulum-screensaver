#!/bin/bash

set -ex



# C_FLAGS="-Wall -Wextra -lraylib -lGL -lm -lpthread -ldl -lrt -lX11"
C_FLAGS="-Wall -Wextra -O3 -lraylib -lGL -lm -lpthread -ldl -lrt -lX11 -I/usr/local/include -L/usr/local/lib"
CC="gcc"


$CC ./main.c $C_FLAGS -o main
