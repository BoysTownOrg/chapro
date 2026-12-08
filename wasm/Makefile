-include .env
-include ../../../2026_Quick_Tests/Web_Apps/qCLS/.env

CC = emcc
NODE = node
CFLAGS = -O3 -std=c99 -I..

FTP_HOST ?= audres.org
PUBLIC_HOST ?= audres.org
FTP_DIR ?= chapro

CHAPRO_SOURCES = \
	../cha_core.c ../cha_scale.c ../db.c ../fft.c ../rfft.c \
	../agc_prepare.c ../agc_process.c \
	../iirfb_design.c ../iirfb_prepare.c ../iirfb_process.c \
	../ciirfb_design.c ../ciirfb_prepare.c ../ciirfb_process.c \
	../dciirfb_prepare.c ../dciirfb_process.c \
	../icmp_prepare.c ../icmp_process.c \
	main.c

EXPORTS = -s EXPORTED_FUNCTIONS="['_cha_version','_wasm_process_icmp','_wasm_process_wdrc','_malloc','_free']"
METHODS = -s EXPORTED_RUNTIME_METHODS="['ccall','cwrap','HEAPF32']"
WASM_FLAGS = -s MODULARIZE=1 -s EXPORT_NAME="createChapro" -s ALLOW_MEMORY_GROWTH=1

WEB_FILES = index.html app.js chapro.js chapro.wasm carrots.wav

.PHONY: all test clean em deploy

all: chapro.js carrots.wav

chapro.js chapro.wasm: $(CHAPRO_SOURCES) ../chapro.h ../version.h
	$(CC) $(CFLAGS) $(CHAPRO_SOURCES) -o chapro.js $(EXPORTS) $(METHODS) $(WASM_FLAGS) -lm

carrots.wav: ../test/carrots.wav
	cp ../test/carrots.wav carrots.wav

test: all
	$(NODE) --check app.js
	$(NODE) test_wasm.mjs

clean:
	rm -f chapro.js chapro.wasm

em:
	@echo "source ~/emsdk/emsdk_env.sh"

deploy: all
	@if [ -z "$(FTP_CREDS)" ]; then \
		echo "Error: FTP_CREDS environment variable is not set. Use: FTP_CREDS='user:pass' make deploy"; \
		exit 1; \
	fi
	@set -e; for f in $(WEB_FILES); do \
		echo "Uploading $$f -> ftp://$(FTP_HOST)/$(FTP_DIR)/$$f"; \
		curl -sS --ftp-create-dirs -T $$f "ftp://$(FTP_CREDS)@$(FTP_HOST)/$(FTP_DIR)/$$f"; \
	done
	@echo "Verify HTTP status:"
	@curl -sS -I "http://$(PUBLIC_HOST)/$(FTP_DIR)/" | head -n 5 || true
