# CHAPRO

## Synopsis

CHAPRO is a C library of functions for simulating compression hearing-aid signal processing. Two main signal-processing strategies are included:

1. **Instantaneous compression (`icmp`)** with complex filterbank frequency analysis — either a 4th-order complex IIR gammatone filterbank (`ciirfb` / double-precision `dciirfb`) or a complex FIR filterbank (`cfirfb`).
2. **Wide dynamic-range compression (`agc`)** with real filterbank frequency analysis — either FIR (`firfb`) or IIR (`iirfb`), optionally combined with adaptive feedback cancellation (`afc`), nonlinear frequency compression (`nfc`), or speech-in-noise suppression (`sha`).

A modular design facilitates replacing individual signal-processing modules with customized alternatives. Runtime state is organized into a single pointer array (`CHA_PTR`) to support exporting static parameter tables for embedded firmware without recompiling library code.

## Code Example

Generic hearing-aid signal processing with wide dynamic-range compression (AGC) and adaptive feedback cancellation (AFC):

```c
cha_afc_input(cp, x, x, cs);
cha_agc_input(cp, x, x, cs);
cha_iirfb_analyze(cp, x, zz, cs);
cha_agc_channel(cp, zz, zz, cs);
cha_iirfb_synthesize(cp, zz, y, cs);
cha_agc_output(cp, y, y, cs);
cha_afc_output(cp, y, cs);
```

Gammatone filterbank followed by instantaneous compression (`ciirfb` + `icmp`, as in `examples/icmp_demo.c` and `tst_cifsc.c`):

```c
cha_ciirfb_analyze(cp, x, zz, cs);
cha_icmp_process(cp, zz, zz, cs);
cha_ciirfb_synthesize(cp, zz, y, cs);
```

In these calls, `cp` is the CHAPRO state pointer array, `x` is the input chunk, `y` is the output chunk, and `zz` is the multi-channel intermediate buffer (`CHA_CB`).

## Motivation

The objective of this library is to provide a clear, modular reference implementation of hearing-aid signal processing as a foundation for developing and evaluating improved algorithms.

## Building & Installation

### Interactive WebAssembly Demo

Compare **Clear Speech**, **15-band gammatone instantaneous compression** (`ciirfb` / `dciirfb` + `icmp`), and **8-band syllabic WDRC/AGC** (`iirfb` + `agc`) directly in your browser on the `"carrots"` speech passage—complete with live I/O compression curves and hearing-loss presets:

- Live demo: [http://audres.org/chapro/](http://audres.org/chapro/)
- Source & build instructions: `wasm/` (`source ~/emsdk/emsdk_env.sh && make -C wasm test`)

### Quick Start (CMake — No External Dependencies Required)

The core `chapro` library (static and shared), the standalone verification examples (`icmp_demo` and `chapro_suite`), and the Python bindings build directly with CMake on Linux, macOS, and Windows:

```bash
git clone https://github.com/BoysTownOrg/chapro.git
cd chapro
cmake -B build -DBUILD_TESTING=ON
cmake --build build --config Release
(cd build && ctest --output-on-failure -C Release)
```

### Python Bindings

After building the shared library with CMake:

```bash
pip install -r python/requirements.txt
python3 python/chapro.py
```

`python/chapro.py` provides `GammatoneICMP` (complex gammatone `ciirfb` / `dciirfb` + instantaneous compression `icmp`) and `WDRC` (real `iirfb` / `firfb` + multi-channel `agc`) for processing NumPy arrays directly.

### Full Test Suite (Optional `sigpro` and `arsc` Dependencies)

To also build the legacy WAV/MAT and live-audio test programs (`tst_*`, `gha_demo`, `opt_afc`), first install the companion Boys Town libraries:

- [SigPro](https://github.com/BoysTownOrg/sigpro) (basic signal processing & WAV/MAT file I/O)
- [ARSC](https://github.com/BoysTownOrg/arsc) (streaming audio I/O)

When `sigpro` (and optionally `arsc`) headers and libraries are found in `/usr/local/{include,lib}`, CMake automatically enables the corresponding `tst_*` targets. Visual Studio solution files are also provided in `VS15/` and `VS16/` (set the Visual Studio "Working Directory" to `..` when running test programs so they can locate `test/`).

## API Reference

The API is described in the User Manual at [chapro.pdf](https://github.com/BoysTownOrg/chapro/blob/main/chapro.pdf).

## Examples & Tests

- `examples/icmp_demo.c` — standalone gammatone filterbank (`ciirfb` & `dciirfb`) + instantaneous compression (`icmp`) demo & verification test (no external dependencies)
- `examples/chapro_suite.c` — standalone verification tests for `firfb`/`iirfb` + `agc`, dual-instance binaural `afc` re-entrancy, `nfc`, and `sha` (no external dependencies)
- `tst_cifa` / `tst_cifio` / `tst_cifsc` — complex IIR gammatone filterbank analysis, I/O, and instantaneous compression (`ciirfb` + `icmp`)
- `tst_cffa` / `tst_cffio` / `tst_cffsc` — complex FIR filterbank analysis, I/O, and instantaneous compression (`cfirfb` + `icmp`)
- `tst_ffa` / `tst_ffio` / `tst_ffsc` — real FIR filterbank analysis, I/O, and AGC processing
- `tst_ifa` / `tst_ifio` / `tst_ifsc` — real IIR filterbank analysis, I/O, and AGC processing
- `tst_gha` / `gha_demo` — IIR filterbank with AFC + AGC processing
- `tst_nfc` — nonlinear frequency compression
- `tst_sha` — speech-in-noise suppression

## Contributors

Contact Stephen.Neely@boystown.org to contribute code to the repository.

## License

Distributed under a Creative Commons license (BY-NC-SA). See [LICENSE](LICENSE).
