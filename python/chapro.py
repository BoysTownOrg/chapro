"""Python bindings for CHAPRO (including Gammatone filterbank + instantaneous compression)."""

import ctypes
import math
import os
import sys
import numpy as np

NPTR = 64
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

libchapro.cha_icmp_prepare.argtypes = [
    _c_void_p_p, ctypes.POINTER(CHA_CLS), ctypes.c_double, ctypes.c_double, ctypes.c_int,
]
libchapro.cha_icmp_prepare.restype = ctypes.c_int

libchapro.cha_icmp_process.argtypes = [
    _c_void_p_p, _c_float_p, _c_float_p, ctypes.c_int,
]
libchapro.cha_icmp_process.restype = None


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
        if pad:
            x_in = np.pad(x, (0, pad), mode="constant")
        else:
            x_in = x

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


if __name__ == "__main__":
    print(f"Loaded CHAPRO library version: {version()}")
    sr = 24000.0
    ref_pa = 2e-5
    t = np.arange(4800, dtype=np.float64) / sr
    for level_db in (40.0, 90.0):
        amp = ref_pa * (10.0 ** (level_db / 20.0)) * math.sqrt(2.0)
        tone = (amp * np.sin(2.0 * math.pi * 1000.0 * t)).astype(np.float32)
        with GammatoneICMP(sr=sr, max_gain_db=20.0) as proc:
            out = proc.process(tone)
        out_rms = float(np.sqrt(np.mean(out[2400:] ** 2)))
        out_db = 20.0 * math.log10(max(out_rms, 1e-20) / ref_pa)
        print(f"  {level_db:.0f} dB SPL -> {out_db:.2f} dB SPL (gain = {out_db - level_db:+.2f} dB)")
