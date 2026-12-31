#!/usr/bin/fish

emcc --no-entry -O3 -msimd128 -I pffft pffft/pffft.c -o pffft.wasm 
