import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";

const require = createRequire(import.meta.url);
const createChapro = require("./chapro.js");

function rmsDb(arr, start = 0) {
  let sum = 0;
  const count = arr.length - start;
  for (let i = start; i < arr.length; i++) {
    sum += arr[i] * arr[i];
  }
  return 20 * Math.log10(Math.max(Math.sqrt(sum / count), 1e-20));
}

function frameDynamicRangeDb(arr, sr) {
  const win = Math.round(sr * 0.02); // 20 ms frames
  const levels = [];
  for (let i = 0; i + win <= arr.length; i += win) {
    let sum = 0;
    for (let j = 0; j < win; j++) sum += arr[i + j] * arr[i + j];
    levels.push(10 * Math.log10(Math.max(sum / win, 1e-20)));
  }
  levels.sort((a, b) => a - b);
  const active = levels.filter((v) => v > levels[levels.length - 1] - 40);
  const p20 = active[Math.floor(active.length * 0.2)];
  const p95 = active[Math.floor(active.length * 0.95)];
  return p95 - p20;
}

function readWavMono16(filePath) {
  const buf = fs.readFileSync(filePath);
  const sampleRate = buf.readUInt32LE(24);
  let offset = 12;
  while (offset + 8 <= buf.length) {
    const id = buf.toString("ascii", offset, offset + 4);
    const size = buf.readUInt32LE(offset + 4);
    if (id === "data") {
      const n = size / 2;
      const samples = new Float32Array(n);
      for (let i = 0; i < n; i++) {
        samples[i] = buf.readInt16LE(offset + 8 + i * 2) / 32768.0;
      }
      return { sampleRate, samples };
    }
    offset += 8 + size;
  }
  throw new Error("WAV data chunk not found");
}

function runIcmp(Module, input, sr, inputSpl, maxGainDb, delayMs = 4.0, ds = 24, useDouble = 0, profile = 0) {
  const n = input.length;
  const inPtr = Module._malloc(n * 4);
  const outPtr = Module._malloc(n * 4);
  try {
    Module.HEAPF32.set(input, inPtr >> 2);
    const nc = Module._wasm_process_icmp(
      inPtr, outPtr, n, sr, inputSpl, maxGainDb, delayMs, ds, useDouble, profile
    );
    if (nc <= 0) throw new Error(`wasm_process_icmp failed with ${nc}`);
    const out = new Float32Array(n);
    out.set(Module.HEAPF32.subarray(outPtr >> 2, (outPtr >> 2) + n));
    return { nc, out };
  } finally {
    Module._free(inPtr);
    Module._free(outPtr);
  }
}

function runWdrc(Module, input, sr, inputSpl, maxGainDb, attackMs = 5.0, releaseMs = 50.0, cr = 2.0, profile = 0) {
  const n = input.length;
  const inPtr = Module._malloc(n * 4);
  const outPtr = Module._malloc(n * 4);
  try {
    Module.HEAPF32.set(input, inPtr >> 2);
    const nc = Module._wasm_process_wdrc(
      inPtr, outPtr, n, sr, inputSpl, maxGainDb, attackMs, releaseMs, cr, profile
    );
    if (nc <= 0) throw new Error(`wasm_process_wdrc failed with ${nc}`);
    const out = new Float32Array(n);
    out.set(Module.HEAPF32.subarray(outPtr >> 2, (outPtr >> 2) + n));
    return { nc, out };
  } finally {
    Module._free(inPtr);
    Module._free(outPtr);
  }
}

const Module = await createChapro();
const version = Module.ccall("cha_version", "string", [], []);
console.log("Wasm CHAPRO version:", version);

// 1. Tone compression test — ICMP (40 dB vs 90 dB SPL, 20 dB max gain)
const sr = 24000;
const tone = new Float32Array(4800);
for (let i = 0; i < tone.length; i++) {
  tone[i] = Math.sin((2 * Math.PI * 1000 * i) / sr);
}
const inDb = rmsDb(tone, 2400);
const lowIcmp = runIcmp(Module, tone, sr, 40.0, 20.0);
const highIcmp = runIcmp(Module, tone, sr, 90.0, 20.0);
const lowIcmpGain = rmsDb(lowIcmp.out, 2400) - inDb;
const highIcmpGain = rmsDb(highIcmp.out, 2400) - inDb;
console.log(`ICMP Tone 40 dB SPL gain: ${lowIcmpGain.toFixed(2)} dB (nc=${lowIcmp.nc})`);
console.log(`ICMP Tone 90 dB SPL gain: ${highIcmpGain.toFixed(2)} dB (nc=${highIcmp.nc})`);
if (lowIcmpGain - highIcmpGain < 6.0) {
  throw new Error(`Insufficient ICMP compression: ${lowIcmpGain - highIcmpGain} dB`);
}

// 2. Tone compression test — WDRC (45 dB vs 85 dB SPL, 20 dB gain, CR=2)
const lowWdrc = runWdrc(Module, tone, sr, 45.0, 20.0, 5.0, 50.0, 2.0, 0);
const highWdrc = runWdrc(Module, tone, sr, 85.0, 20.0, 5.0, 50.0, 2.0, 0);
const lowWdrcGain = rmsDb(lowWdrc.out, 2400) - inDb;
const highWdrcGain = rmsDb(highWdrc.out, 2400) - inDb;
console.log(`WDRC Tone 45 dB SPL gain: ${lowWdrcGain.toFixed(2)} dB (nc=${lowWdrc.nc})`);
console.log(`WDRC Tone 85 dB SPL gain: ${highWdrcGain.toFixed(2)} dB (nc=${highWdrc.nc})`);
if (lowWdrcGain - highWdrcGain < 10.0) {
  throw new Error(`Insufficient WDRC compression: ${lowWdrcGain - highWdrcGain} dB`);
}

// 3. Carrots passage test (both ICMP and WDRC + sloping profile)
const wavPath = fs.existsSync(path.resolve("carrots.wav"))
  ? path.resolve("carrots.wav")
  : path.resolve("../test/carrots.wav");
const { sampleRate, samples } = readWavMono16(wavPath);
const drIn = frameDynamicRangeDb(samples, sampleRate);

const t0 = performance.now();
const resIcmp = runIcmp(Module, samples, sampleRate, 65.0, 20.0, 4.0, 24, 0, 0);
const tIcmp = performance.now() - t0;

const t1 = performance.now();
const resWdrc = runWdrc(Module, samples, sampleRate, 65.0, 20.0, 5.0, 50.0, 2.0, 0);
const tWdrc = performance.now() - t1;

for (let i = 0; i < samples.length; i++) {
  if (!Number.isFinite(resIcmp.out[i])) throw new Error(`Non-finite ICMP sample at ${i}`);
  if (!Number.isFinite(resWdrc.out[i])) throw new Error(`Non-finite WDRC sample at ${i}`);
}
const drIcmp = frameDynamicRangeDb(resIcmp.out, sampleRate);
const drWdrc = frameDynamicRangeDb(resWdrc.out, sampleRate);
const gainIcmp = rmsDb(resIcmp.out) - rmsDb(samples);
const gainWdrc = rmsDb(resWdrc.out) - rmsDb(samples);
const dur = samples.length / sampleRate;

console.log(
  `Carrots ICMP (${dur.toFixed(2)}s): ${tIcmp.toFixed(1)} ms (${(dur / (tIcmp / 1000)).toFixed(1)}x RT), ` +
  `gain ${gainIcmp >= 0 ? "+" : ""}${gainIcmp.toFixed(2)} dB, DR ${drIn.toFixed(2)} -> ${drIcmp.toFixed(2)} dB`
);
console.log(
  `Carrots WDRC (${dur.toFixed(2)}s): ${tWdrc.toFixed(1)} ms (${(dur / (tWdrc / 1000)).toFixed(1)}x RT), ` +
  `gain ${gainWdrc >= 0 ? "+" : ""}${gainWdrc.toFixed(2)} dB, DR ${drIn.toFixed(2)} -> ${drWdrc.toFixed(2)} dB`
);
if (drIcmp >= drIn) throw new Error(`Expected ICMP DR reduction, got ${drIn} -> ${drIcmp}`);
if (drWdrc >= drIn) throw new Error(`Expected WDRC DR reduction, got ${drIn} -> ${drWdrc}`);

// Verify sloping profile runs cleanly
const slopeRes = runIcmp(Module, tone, sr, 65.0, 20.0, 4.0, 24, 0, 1);
if (!Number.isFinite(slopeRes.out[3000])) throw new Error("Sloping profile produced non-finite output");

console.log("PASS: Wasm CHAPRO ICMP + WDRC verification succeeded.");
