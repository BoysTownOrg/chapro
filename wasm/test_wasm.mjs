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
    const db = 10 * Math.log10(Math.max(sum / win, 1e-20));
    levels.push(db);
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

function runIcmp(Module, input, sr, inputSpl, maxGainDb, delayMs = 4.0, ds = 24, useDouble = 0) {
  const n = input.length;
  const inPtr = Module._malloc(n * 4);
  const outPtr = Module._malloc(n * 4);
  try {
    Module.HEAPF32.set(input, inPtr >> 2);
    const nc = Module._wasm_process_icmp(
      inPtr, outPtr, n, sr, inputSpl, maxGainDb, delayMs, ds, useDouble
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

const Module = await createChapro();
const version = Module.ccall("cha_version", "string", [], []);
console.log("Wasm CHAPRO version:", version);

// 1. Tone compression test (40 dB vs 90 dB SPL, 20 dB max gain)
const sr = 24000;
const tone = new Float32Array(4800);
for (let i = 0; i < tone.length; i++) {
  tone[i] = Math.sin((2 * Math.PI * 1000 * i) / sr);
}
const inDb = rmsDb(tone, 2400);
const low = runIcmp(Module, tone, sr, 40.0, 20.0);
const high = runIcmp(Module, tone, sr, 90.0, 20.0);
const lowGain = rmsDb(low.out, 2400) - inDb;
const highGain = rmsDb(high.out, 2400) - inDb;
console.log(`Tone 40 dB SPL gain: ${lowGain.toFixed(2)} dB (nc=${low.nc})`);
console.log(`Tone 90 dB SPL gain: ${highGain.toFixed(2)} dB (nc=${high.nc})`);
if (lowGain - highGain < 6.0) {
  throw new Error(`Insufficient compression: ${lowGain - highGain} dB`);
}

// 2. Carrots passage test
const wavPath = path.resolve("carrots.wav");
const { sampleRate, samples } = readWavMono16(wavPath);
const t0 = performance.now();
const res = runIcmp(Module, samples, sampleRate, 65.0, 20.0, 4.0, 24, 0);
const elapsedMs = performance.now() - t0;
for (let i = 0; i < res.out.length; i++) {
  if (!Number.isFinite(res.out[i])) throw new Error(`Non-finite sample at ${i}`);
}
const drIn = frameDynamicRangeDb(samples, sampleRate);
const drOut = frameDynamicRangeDb(res.out, sampleRate);
const gainDb = rmsDb(res.out) - rmsDb(samples);
const speedRatio = (samples.length / sampleRate) / (elapsedMs / 1000);
console.log(
  `Carrots (${(samples.length / sampleRate).toFixed(2)}s @ ${sampleRate} Hz): ` +
  `processed in ${elapsedMs.toFixed(1)} ms (${speedRatio.toFixed(1)}x RT), ` +
  `overall gain ${gainDb >= 0 ? "+" : ""}${gainDb.toFixed(2)} dB, ` +
  `speech dynamic range ${drIn.toFixed(2)} -> ${drOut.toFixed(2)} dB`
);
if (drOut >= drIn) {
  throw new Error(`Expected speech dynamic range compression, got ${drIn} -> ${drOut}`);
}
console.log("PASS: Wasm CHAPRO ICMP verification succeeded.");
