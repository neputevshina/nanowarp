#!/usr/bin/fish

emcc --no-entry -sASSERTIONS=0 -O3 -sEXPORTED_RUNTIME_METHODS='["cwrap", "HEAP8"]' -msimd128 -I pffft pffft/pffft.c -o pffft.wasm 
