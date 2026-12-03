"""Python bindings for CHAPRO (Gammatone+ICMP and FIR/IIR+WDRC/AGC)."""

import ctypes
import math
import os
import sys
import numpy as np

NPTR = 64
DSL_MXCH = 32
CLS_MXCH = 32
_CC_IDX = 3


def _get_lib_names():
    if sys.platform == "darwin":
        return ["libchapro.dylib"]
    if sys.platform == "win32":
        return ["chapro.dll", "libchapro.dll"]
    return ["libchapro.so"]


def _load_library(lib_path=None):
    candidates = []
    if lib_path:
        candidates.append(lib_path)
    env_path = os.environ.get("CHAPRO_LIB_PATH")
    if env_path:
        candidates.append(env_path)

    root_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    for sub in ("build", os.path.join("build", "Release"), os.path.join("build", "Debug")):
        for name in _get_lib_names():
            candidates.append(os.path.join(root_dir, sub, name))

    last_err = None
    for path in candidates:
        if os.path.exists(path):
            try:
                return ctypes.CDLL(path)
            except OSError as exc:
                last_err = exc

    tried = ", ".join(candidates)
    raise OSError(
        f"Could not load CHAPRO shared library. Build with CMake first "
        f"(cmake -B build && cmake --build build) or set CHAPRO_LIB_PATH. Tried: {tried}"
    ) from last_err


class CHA_DSL(ctypes.Structure):
    """Mirror of the C CHA_DSL structure in chapro.h."""

    _fields_ = [
        ("attack", ctypes.c_double),
        ("release", ctypes.c_double),
        ("maxdB", ctypes.c_double),
        ("ear", ctypes.c_int32),
        ("nchannel", ctypes.c_int32),
        ("cross_freq", ctypes.c_double * DSL_MXCH),
        ("tkgain", ctypes.c_double * DSL_MXCH),
        ("cr", ctypes.c_double * DSL_MXCH),
        ("tk", ctypes.c_double * DSL_MXCH),
        ("bolt", ctypes.c_double * DSL_MXCH),
    ]


class CHA_WDRC(ctypes.Structure):
    """Mirror of the C CHA_WDRC structure in chapro.h."""

    _fields_ = [
        ("attack", ctypes.c_double),
        ("release", ctypes.c_double),
        ("fs", ctypes.c_double),
        ("maxdB", ctypes.c_double),
        ("tkgain", ctypes.c_double),
        ("tk", ctypes.c_double),
        ("cr", ctypes.c_double),
        ("bolt", ctypes.c_double),
        ("td", ctypes.c_double),
        ("nz", ctypes.c_int32),
        ("nw", ctypes.c_int32),
        ("wt", ctypes.c_int32),
    ]


class CHA_CLS(ctypes.Structure):
    """Mirror of the C CHA_CLS structure in chapro.h."""

    _fields_ = [
        ("cm", ctypes.c_int32),
        ("nc", ctypes.c_int32),
        ("fc", ctypes.c_double * CLS_MXCH),
        ("bw", ctypes.c_double * CLS_MXCH),
        ("Gcs", ctypes.c_double * CLS_MXCH),
        ("Gcm", ctypes.c_double * CLS_MXCH),
        ("Gce", ctypes.c_double * CLS_MXCH),
        ("Gmx", ctypes.c_double * CLS_MXCH),
        ("Lcs", ctypes.c_double * CLS_MXCH),
        ("Lcm", ctypes.c_double * CLS_MXCH),
        ("Lce", ctypes.c_double * CLS_MXCH),
        ("Lmx", ctypes.c_double * CLS_MXCH),
    ]


libchapro = _load_library()

_c_void_p_p = ctypes.POINTER(ctypes.c_void_p)
_c_float_p = ctypes.POINTER(ctypes.c_float)
_c_double_p = ctypes.POINTER(ctypes.c_double)
_c_int_p = ctypes.POINTER(ctypes.c_int)

libchapro.cha_version.argtypes = []
libchapro.cha_version.restype = ctypes.c_char_p

libchapro.cha_cleanup.argtypes = [_c_void_p_p]
libchapro.cha_cleanup.restype = None

# Complex IIR gammatone filterbank (single and double precision)
libchapro.cha_ciirfb_design.argtypes = [
    _c_float_p, _c_float_p, _c_float_p, _c_int_p,
    ctypes.c_int, _c_double_p, _c_double_p, ctypes.c_double, ctypes.c_double,
]
libchapro.cha_ciirfb_design.restype = ctypes.c_int

for _prefix in ("cha_ciirfb", "cha_dciirfb"):
    getattr(libchapro, f"{_prefix}_prepare").argtypes = [
        _c_void_p_p, _c_float_p, _c_float_p, _c_float_p, _c_int_p,
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
    ]
    getattr(libchapro, f"{_prefix}_prepare").restype = ctypes.c_int

    getattr(libchapro, f"{_prefix}_analyze").argtypes = [
        _c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int,
    ]
    getattr(libchapro, f"{_prefix}_analyze").restype = None

    getattr(libchapro, f"{_prefix}_synthesize").argtypes = [
        _c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int,
    ]
    getattr(libchapro, f"{_prefix}_synthesize").restype = None

# Instantaneous compression
libchapro.cha_icmp_prepare.argtypes = [
    _c_void_p_p, ctypes.POINTER(CHA_CLS), ctypes.c_double, ctypes.c_double, ctypes.c_int,
]
libchapro.cha_icmp_prepare.restype = ctypes.c_int

libchapro.cha_icmp_process.argtypes = [
    _c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int,
]
libchapro.cha_icmp_process.restype = None

# Real FIR & IIR filterbanks + WDRC/AGC
libchapro.cha_firfb_prepare.argtypes = [
    _c_void_p_p, _c_double_p, ctypes.c_int, ctypes.c_double,
    ctypes.c_int, ctypes.c_int, ctypes.c_int,
]
libchapro.cha_firfb_prepare.restype = ctypes.c_int
libchapro.cha_firfb_analyze.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_firfb_analyze.restype = None
libchapro.cha_firfb_synthesize.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_firfb_synthesize.restype = None

libchapro.cha_iirfb_design.argtypes = [
    _c_float_p, _c_float_p, _c_float_p, _c_int_p,
    _c_double_p, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
]
libchapro.cha_iirfb_design.restype = ctypes.c_int
libchapro.cha_iirfb_prepare.argtypes = [
    _c_void_p_p, _c_float_p, _c_float_p, _c_float_p, _c_int_p,
    ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
]
libchapro.cha_iirfb_prepare.restype = ctypes.c_int
libchapro.cha_iirfb_analyze.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_iirfb_analyze.restype = None
libchapro.cha_iirfb_synthesize.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_iirfb_synthesize.restype = None

libchapro.cha_agc_prepare.argtypes = [
    _c_void_p_p, ctypes.POINTER(CHA_DSL), ctypes.POINTER(CHA_WDRC),
]
libchapro.cha_agc_prepare.restype = ctypes.c_int
libchapro.cha_agc_input.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_agc_input.restype = None
libchapro.cha_agc_channel.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_agc_channel.restype = None
libchapro.cha_agc_output.argtypes = [_c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int]
libchapro.cha_agc_output.restype = None


def version():
    """Return the CHAPRO library version string."""
    return libchapro.cha_version().decode("utf-8")


def default_gammatone_bands(sr=24000.0, nm=5, po=3):
    """Compute default gammatone center frequencies and bandwidths (Hz)."""
    fmid = 1000.0
    lfbw = fmid / nm
    nh = int(math.floor(math.log2(sr / 2000.0) * po))
    nc = min(nh + nm, CLS_MXCH)
    fc = np.zeros(nc, dtype=np.float64)
    bw = np.zeros(nc, dtype=np.float64)
    for i in range(nm - 1):
        fc[i] = lfbw * (i + 1)
        bw[i] = lfbw
    fc[nm - 1] = fmid
    bw[nm - 1] = fmid * (2.0 ** (0.5 / po) - (nm - 0.5) / nm)
    for i in range(nm, nc):
        fc[i] = fmid * (2.0 ** ((i - nm + 1.0) / po))
        bw[i] = fmid * (2.0 ** ((i - nm + 1.5) / po) - 2.0 ** ((i - nm + 0.5) / po))
    return fc, bw


class GammatoneICMP:
    """Gammatone filterbank (ciirfb/dciirfb) + instantaneous compression (icmp) processor."""

    def __init__(
        self,
        sr=24000.0,
        chunk_size=32,
        target_delay_ms=4.0,
        downsample=24,
        max_gain_db=20.0,
        nm=5,
        po=3,
        order=4,
        ref_pa=2e-5,
        double_precision=False,
        cls=None,
    ):
        self.sr = float(sr)
        self.chunk_size = int(chunk_size)
        self.double_precision = bool(double_precision)
        self._cp = (ctypes.c_void_p * NPTR)()
        self._closed = False

        if cls is None:
            fc, bw = default_gammatone_bands(self.sr, nm=nm, po=po)
            cls = CHA_CLS()
            cls.cm = 1
            cls.nc = len(fc)
            for k in range(cls.nc):
                cls.fc[k] = fc[k]
                cls.bw[k] = bw[k]
                cls.Lcs[k] = 0.0
                cls.Lcm[k] = 50.0
                cls.Lce[k] = 100.0
                cls.Lmx[k] = 120.0
                cls.Gcs[k] = float(max_gain_db)
                cls.Gcm[k] = float(max_gain_db) * 0.5
                cls.Gce[k] = 0.0
                cls.Gmx[k] = 90.0
        self.cls = cls

        nc = cls.nc
        z = (ctypes.c_float * (nc * order * 2))()
        p = (ctypes.c_float * (nc * order * 2))()
        g = (ctypes.c_float * (nc * 2))()
        d = (ctypes.c_int * nc)()

        libchapro.cha_ciirfb_design(
            z, p, g, d, nc, cls.fc, cls.bw, self.sr, float(target_delay_ms)
        )
        if self.double_precision:
            libchapro.cha_dciirfb_prepare(
                self._cp, z, p, g, d, nc, int(order), self.sr, self.chunk_size
            )
            self._analyze = libchapro.cha_dciirfb_analyze
            self._synthesize = libchapro.cha_dciirfb_synthesize
        else:
            libchapro.cha_ciirfb_prepare(
                self._cp, z, p, g, d, nc, int(order), self.sr, self.chunk_size
            )
            self._analyze = libchapro.cha_ciirfb_analyze
            self._synthesize = libchapro.cha_ciirfb_synthesize

        libchapro.cha_icmp_prepare(
            self._cp, ctypes.byref(cls), self.sr, float(ref_pa), int(downsample)
        )

    def process(self, signal):
        """Process a 1-D waveform (in Pa) and return the compressed float32 output."""
        if self._closed:
            raise RuntimeError("GammatoneICMP instance has been closed")

        x = np.ascontiguousarray(signal, dtype=np.float32)
        if x.ndim != 1:
            raise ValueError("signal must be a 1-D array")

        n = x.shape[0]
        cs = self.chunk_size
        pad = (-n) % cs
        x_in = np.pad(x, (0, pad), mode="constant") if pad else x
        y_out = np.zeros_like(x_in, dtype=np.float32)
        cb_ptr = ctypes.cast(self._cp[_CC_IDX], _c_float_p)

        for offset in range(0, x_in.shape[0], cs):
            x_ptr = x_in[offset:].ctypes.data_as(_c_float_p)
            y_ptr = y_out[offset:].ctypes.data_as(_c_float_p)
            self._analyze(self._cp, x_ptr, cb_ptr, cs)
            libchapro.cha_icmp_process(self._cp, cb_ptr, cb_ptr, cs)
            self._synthesize(self._cp, cb_ptr, y_ptr, cs)

        return y_out[:n]

    def close(self):
        if not self._closed:
            libchapro.cha_cleanup(self._cp)
            self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def __del__(self):
        self.close()


class WDRC:
    """Multi-channel WDRC/AGC processor with real IIR or FIR filterbank."""

    def __init__(
        self,
        sr=24000.0,
        chunk_size=32,
        filterbank="iir",
        dsl=None,
        agc=None,
    ):
        if filterbank not in ("iir", "fir"):
            raise ValueError("filterbank must be 'iir' or 'fir'")
        self.sr = float(sr)
        self.chunk_size = int(chunk_size)
        self.filterbank = filterbank
        self._cp = (ctypes.c_void_p * NPTR)()
        self._closed = False

        if dsl is None:
            cross_freq = [317.1666, 502.9734, 797.6319, 1264.9, 2005.9, 3181.1, 5044.7]
            dsl = CHA_DSL()
            dsl.attack = 5.0
            dsl.release = 50.0
            dsl.maxdB = 119.0
            dsl.ear = 0
            dsl.nchannel = len(cross_freq) + 1
            for k, f in enumerate(cross_freq):
                dsl.cross_freq[k] = f
            for k in range(dsl.nchannel):
                dsl.tkgain[k] = 15.0
                dsl.cr[k] = 2.0
                dsl.tk[k] = 30.0
                dsl.bolt[k] = 105.0
        self.dsl = dsl

        if agc is None:
            agc = CHA_WDRC(1.0, 50.0, self.sr, dsl.maxdB, 0.0, 105.0, 10.0, 105.0, 2.5, 4, 256, 0)
        self.agc = agc

        nc = dsl.nchannel
        if filterbank == "iir":
            nz = agc.nz if agc.nz > 0 else 4
            z = (ctypes.c_float * (nc * nz * 2))()
            p = (ctypes.c_float * (nc * nz * 2))()
            g = (ctypes.c_float * nc)()
            d = (ctypes.c_int * nc)()
            libchapro.cha_iirfb_design(z, p, g, d, dsl.cross_freq, nc, nz, self.sr, agc.td)
            libchapro.cha_iirfb_prepare(self._cp, z, p, g, d, nc, nz, self.sr, self.chunk_size)
            self._analyze = libchapro.cha_iirfb_analyze
            self._synthesize = libchapro.cha_iirfb_synthesize
        else:
            nw = agc.nw if agc.nw > 0 else 256
            libchapro.cha_firfb_prepare(
                self._cp, dsl.cross_freq, nc, self.sr, nw, agc.wt, self.chunk_size
            )
            self._analyze = libchapro.cha_firfb_analyze
            self._synthesize = libchapro.cha_firfb_synthesize

        libchapro.cha_agc_prepare(self._cp, ctypes.byref(dsl), ctypes.byref(agc))

    def process(self, signal):
        """Process a 1-D full-scale waveform (full-scale = maxdB SPL) and return float32 output."""
        if self._closed:
            raise RuntimeError("WDRC instance has been closed")

        x = np.ascontiguousarray(signal, dtype=np.float32)
        if x.ndim != 1:
            raise ValueError("signal must be a 1-D array")

        n = x.shape[0]
        cs = self.chunk_size
        pad = (-n) % cs
        x_in = np.pad(x, (0, pad), mode="constant") if pad else x
        y_out = np.zeros_like(x_in, dtype=np.float32)
        tmp = np.zeros(cs, dtype=np.float32)
        cb = np.zeros(cs * self.dsl.nchannel * 2, dtype=np.float32)

        tmp_ptr = tmp.ctypes.data_as(_c_float_p)
        cb_ptr = cb.ctypes.data_as(_c_float_p)

        for offset in range(0, x_in.shape[0], cs):
            x_ptr = x_in[offset:].ctypes.data_as(_c_float_p)
            y_ptr = y_out[offset:].ctypes.data_as(_c_float_p)
            libchapro.cha_agc_input(self._cp, x_ptr, tmp_ptr, cs)
            self._analyze(self._cp, tmp_ptr, cb_ptr, cs)
            libchapro.cha_agc_channel(self._cp, cb_ptr, cb_ptr, cs)
            self._synthesize(self._cp, cb_ptr, tmp_ptr, cs)
            libchapro.cha_agc_output(self._cp, tmp_ptr, y_ptr, cs)

        return y_out[:n]

    def close(self):
        if not self._closed:
            libchapro.cha_cleanup(self._cp)
            self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def __del__(self):
        self.close()


if __name__ == "__main__":
    print(f"Loaded CHAPRO library version: {version()}")
    sr = 24000.0
    ref_pa = 2e-5
    t = np.arange(4800, dtype=np.float64) / sr

    print("GammatoneICMP:")
    for level_db in (40.0, 90.0):
        amp = ref_pa * (10.0 ** (level_db / 20.0)) * math.sqrt(2.0)
        tone = (amp * np.sin(2.0 * math.pi * 1000.0 * t)).astype(np.float32)
        with GammatoneICMP(sr=sr, max_gain_db=20.0) as proc:
            out = proc.process(tone)
        out_rms = float(np.sqrt(np.mean(out[2400:] ** 2)))
        out_db = 20.0 * math.log10(max(out_rms, 1e-20) / ref_pa)
        print(f"  {level_db:.0f} dB SPL -> {out_db:.2f} dB SPL (gain = {out_db - level_db:+.2f} dB)")

    print("WDRC (IIR+AGC):")
    max_db = 119.0
    for level_db in (45.0, 85.0):
        amp = (10.0 ** ((level_db - max_db) / 20.0)) * math.sqrt(2.0)
        tone = (amp * np.sin(2.0 * math.pi * 1000.0 * t)).astype(np.float32)
        with WDRC(sr=sr, filterbank="iir") as proc:
            out = proc.process(tone)
        out_rms = float(np.sqrt(np.mean(out[2400:] ** 2)))
        out_db = max_db + 20.0 * math.log10(max(out_rms, 1e-20))
        print(f"  {level_db:.0f} dB SPL -> {out_db:.2f} dB SPL (gain = {out_db - level_db:+.2f} dB)")
