CLANG    ?= /opt/homebrew/opt/llvm/bin/clang
WASM_OPT ?= wasm-opt
WASM_VAL ?= wasm-validate
RUST_LD  := $(HOME)/.rustup/toolchains/stable-aarch64-apple-darwin/lib/rustlib/aarch64-apple-darwin/bin/gcc-ld:$(HOME)/.rustup/toolchains/stable-aarch64-apple-darwin/lib/rustlib/aarch64-apple-darwin/bin

all: dist/omegafold.wasm dist/index.html

dist/omegafold.wasm: src/omegafold.c
	@mkdir -p dist
	PATH="$(RUST_LD):$$PATH" $(CLANG) --target=wasm32 -O3 -msimd128 -fno-builtin -nostdlib \
	  -Wl,--no-entry -Wl,--export-dynamic src/omegafold.c -o dist/omegafold.raw.wasm
	$(WASM_OPT) -O3 --enable-simd --enable-bulk-memory dist/omegafold.raw.wasm -o dist/omegafold.wasm
	@rm -f dist/omegafold.raw.wasm
	$(WASM_VAL) dist/omegafold.wasm

dist/index.html: dist/omegafold.wasm build_web.js
	node build_web.js

.PHONY: all
