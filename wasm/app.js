(() => {
  "use strict";

  // DOM elements
  const statusBadge = document.getElementById("statusBadge");
  const statusText = document.getElementById("statusText");
  const btnClear = document.getElementById("btnClear");
  const btnIcmp = document.getElementById("btnIcmp");
  const btnWdrc = document.getElementById("btnWdrc");
  const btnPlay = document.getElementById("btnPlay");
  const btnRestart = document.getElementById("btnRestart");
  const btnUpload = document.getElementById("btnUpload");
  const btnDownload = document.getElementById("btnDownload");
  const fileInput = document.getElementById("fileInput");
  const chkLevelMatch = document.getElementById("chkLevelMatch");
  const chkLoop = document.getElementById("chkLoop");
  const timeReadout = document.getElementById("timeReadout");
  const clipLabel = document.getElementById("clipLabel");
  const ioLabel = document.getElementById("ioLabel");
  const canvas = document.getElementById("waveform");
  const ctx2d = canvas.getContext("2d");
  const ioCanvas = document.getElementById("ioCurve");
  const ioCtx = ioCanvas.getContext("2d");

  const rngGain = document.getElementById("rngGain");
  const rngSpl = document.getElementById("rngSpl");
  const selProfile = document.getElementById("selProfile");
  const rngDelay = document.getElementById("rngDelay");
  const selDs = document.getElementById("selDs");
  const selPrec = document.getElementById("selPrec");
  const rngCr = document.getElementById("rngCr");
  const rngAtk = document.getElementById("rngAtk");
  const rngRel = document.getElementById("rngRel");

  const valGain = document.getElementById("valGain");
  const valSpl = document.getElementById("valSpl");
  const valDelay = document.getElementById("valDelay");
  const valCr = document.getElementById("valCr");
  const valAtk = document.getElementById("valAtk");
  const valRel = document.getElementById("valRel");

  const metVersion = document.getElementById("metVersion");
  const metIcmp = document.getElementById("metIcmp");
  const metWdrc = document.getElementById("metWdrc");
  const metSpeed = document.getElementById("metSpeed");

  // Application state
  let wasmModule = null;
  let audioCtx = null;
  let sampleRate = 24000;
  let clearSamples = null;
  let icmpRawSamples = null;
  let wdrcRawSamples = null;
  let clearPlayBuffer = null;
  let icmpPlayBuffer = null;
  let wdrcPlayBuffer = null;
  let currentFileName = "carrots.wav";

  // Synchronized A/B/C playback state
  let mode = "clear";            // "clear" | "icmp" | "wdrc"
  let isPlaying = false;
  let playbackOffset = 0;
  let playbackStartCtxTime = 0;
  let srcClear = null;
  let srcIcmp = null;
  let srcWdrc = null;
  let gainClear = null;
  let gainIcmp = null;
  let gainWdrc = null;
  let rafId = null;
  let reprocessTimer = null;

  // Cached waveform envelopes
  let envClear = null;
  let envIcmp = null;
  let envWdrc = null;

  function setStatus(kind, msg) {
    statusBadge.className = `badge ${kind}`;
    statusText.textContent = msg;
  }

  function formatTime(sec) {
    const s = Math.max(0, sec);
    const m = Math.floor(s / 60);
    const r = s - m * 60;
    return `${m}:${r < 10 ? "0" : ""}${r.toFixed(1)}`;
  }

  function computeRms(arr) {
    let sum = 0;
    for (let i = 0; i < arr.length; i++) sum += arr[i] * arr[i];
    return Math.sqrt(sum / Math.max(arr.length, 1));
  }

  function computePeak(arr) {
    let pk = 0;
    for (let i = 0; i < arr.length; i++) {
      const a = Math.abs(arr[i]);
      if (a > pk) pk = a;
    }
    return pk;
  }

  function frameDynamicRangeDb(arr, sr) {
    const win = Math.max(1, Math.round(sr * 0.02));
    const levels = [];
    for (let i = 0; i + win <= arr.length; i += win) {
      let sum = 0;
      for (let j = 0; j < win; j++) sum += arr[i + j] * arr[i + j];
      levels.push(10 * Math.log10(Math.max(sum / win, 1e-20)));
    }
    if (levels.length < 5) return 0;
    levels.sort((a, b) => a - b);
    const maxL = levels[levels.length - 1];
    const active = levels.filter((v) => v > maxL - 40);
    if (active.length < 5) return 0;
    const p20 = active[Math.floor(active.length * 0.2)];
    const p95 = active[Math.floor(active.length * 0.95)];
    return p95 - p20;
  }

  function profileGainDb(freqHz, baseGainDb, profile) {
    if (profile === 0 || baseGainDb <= 0) return baseGainDb;
    let t = 0;
    if (freqHz >= 4000) t = 1;
    else if (freqHz > 500) t = Math.log2(freqHz / 500) / 3.0;
    if (profile === 1) return baseGainDb * (0.35 + 0.65 * t);
    return Math.min(60, baseGainDb * (0.20 + 1.15 * t));
  }

  function icmpOutputSpl(lin, gcs) {
    const gcm = gcs * 0.5;
    let g;
    if (lin <= 0) g = gcs;
    else if (lin <= 50) g = gcm + (gcs - gcm) * ((50 - lin) / 50);
    else if (lin <= 100) g = gcm * ((100 - lin) / 50);
    else g = 0;
    const head = 120 - lin;
    if (g > head) g = head;
    else if (g > 90) g = 90;
    else if (g < 0) g = 0;
    return lin + g;
  }

  function wdrcOutputSpl(lin, tkgain, cr) {
    const tk = 30.0;
    const bolt = 105.0;
    let lout;
    if (lin <= tk) {
      lout = lin + tkgain;
    } else {
      lout = tk + tkgain + (lin - tk) / cr;
    }
    if (lout > bolt) {
      lout = bolt + (lout - bolt) / 10.0;
    }
    return Math.min(119.0, lout);
  }

  function drawIoCurve() {
    const w = ioCanvas.width;
    const h = ioCanvas.height;
    const padL = 34, padR = 12, padT = 12, padB = 24;
    const pw = w - padL - padR;
    const ph = h - padT - padB;
    const toX = (db) => padL + (db / 120) * pw;
    const toY = (db) => padT + (1 - db / 120) * ph;

    ioCtx.clearRect(0, 0, w, h);
    ioCtx.fillStyle = "#0f172a";
    ioCtx.fillRect(0, 0, w, h);

    // Grid lines
    ioCtx.strokeStyle = "rgba(148, 163, 184, 0.16)";
    ioCtx.lineWidth = 1;
    ioCtx.fillStyle = "#94a3b8";
    ioCtx.font = "10px -apple-system, sans-serif";
    for (let db = 0; db <= 120; db += 30) {
      const x = toX(db);
      const y = toY(db);
      ioCtx.beginPath(); ioCtx.moveTo(x, padT); ioCtx.lineTo(x, padT + ph); ioCtx.stroke();
      ioCtx.beginPath(); ioCtx.moveTo(padL, y); ioCtx.lineTo(padL + pw, y); ioCtx.stroke();
      ioCtx.textAlign = "center";
      ioCtx.fillText(`${db}`, x, h - 8);
      ioCtx.textAlign = "right";
      ioCtx.fillText(`${db}`, padL - 5, y + 3);
    }

    // Unity diagonal (Clear Speech)
    ioCtx.save();
    ioCtx.setLineDash([4, 4]);
    ioCtx.strokeStyle = "rgba(96, 165, 250, 0.55)";
    ioCtx.lineWidth = 1.5;
    ioCtx.beginPath();
    ioCtx.moveTo(toX(0), toY(0));
    ioCtx.lineTo(toX(120), toY(120));
    ioCtx.stroke();
    ioCtx.restore();

    const baseGain = parseFloat(rngGain.value);
    const inputSpl = parseFloat(rngSpl.value);
    const profile = parseInt(selProfile.value, 10);
    const cr = parseFloat(rngCr.value);
    const refFreq = profile === 0 ? 1000 : 4000;
    const bandGain = profileGainDb(refFreq, baseGain, profile);
    ioLabel.textContent = profile === 0 ? "I/O Curve (Flat)" : "I/O Curve (at 4 kHz)";

    // Current input SPL vertical guide
    ioCtx.save();
    ioCtx.setLineDash([2, 3]);
    ioCtx.strokeStyle = "rgba(248, 250, 252, 0.45)";
    ioCtx.lineWidth = 1;
    ioCtx.beginPath();
    ioCtx.moveTo(toX(inputSpl), padT);
    ioCtx.lineTo(toX(inputSpl), padT + ph);
    ioCtx.stroke();
    ioCtx.restore();

    const plotCurve = (fn, color, lineW) => {
      ioCtx.strokeStyle = color;
      ioCtx.lineWidth = lineW;
      ioCtx.beginPath();
      for (let db = 0; db <= 120; db += 2) {
        const yv = Math.max(0, Math.min(120, fn(db)));
        if (db === 0) ioCtx.moveTo(toX(db), toY(yv));
        else ioCtx.lineTo(toX(db), toY(yv));
      }
      ioCtx.stroke();
    };

    plotCurve((d) => wdrcOutputSpl(d, bandGain, cr), mode === "wdrc" ? "#a78bfa" : "rgba(167,139,250,0.65)", mode === "wdrc" ? 2.5 : 1.7);
    plotCurve((d) => icmpOutputSpl(d, bandGain), mode === "icmp" ? "#2dd4bf" : "rgba(45,212,191,0.7)", mode === "icmp" ? 2.5 : 1.7);

    // Operating-point dots at current input SPL
    const dot = (x, y, color) => {
      ioCtx.fillStyle = color;
      ioCtx.beginPath();
      ioCtx.arc(x, y, 3.5, 0, Math.PI * 2);
      ioCtx.fill();
    };
    dot(toX(inputSpl), toY(Math.min(120, icmpOutputSpl(inputSpl, bandGain))), "#2dd4bf");
    dot(toX(inputSpl), toY(Math.min(120, wdrcOutputSpl(inputSpl, bandGain, cr))), "#a78bfa");
  }

  function parseWavArrayBuffer(arrayBuffer) {
    const view = new DataView(arrayBuffer);
    if (view.byteLength < 44) throw new Error("WAV file too small");
    const riff = String.fromCharCode(view.getUint8(0), view.getUint8(1), view.getUint8(2), view.getUint8(3));
    const wave = String.fromCharCode(view.getUint8(8), view.getUint8(9), view.getUint8(10), view.getUint8(11));
    if (riff !== "RIFF" || wave !== "WAVE") {
      throw new Error("Unsupported file format (expected PCM WAV)");
    }

    let audioFormat = 1, numChannels = 1, sr = 24000, bitsPerSample = 16;
    let dataOffset = -1, dataSize = 0, offset = 12;
    while (offset + 8 <= view.byteLength) {
      const id = String.fromCharCode(
        view.getUint8(offset), view.getUint8(offset + 1),
        view.getUint8(offset + 2), view.getUint8(offset + 3)
      );
      const size = view.getUint32(offset + 4, true);
      if (id === "fmt ") {
        audioFormat = view.getUint16(offset + 8, true);
        numChannels = view.getUint16(offset + 10, true);
        sr = view.getUint32(offset + 12, true);
        bitsPerSample = view.getUint16(offset + 22, true);
      } else if (id === "data") {
        dataOffset = offset + 8;
        dataSize = Math.min(size, view.byteLength - dataOffset);
        break;
      }
      offset += 8 + size + (size % 2);
    }

    if (dataOffset < 0) throw new Error("WAV data chunk not found");
    const bytesPerSample = bitsPerSample / 8;
    const numFrames = Math.floor(dataSize / (bytesPerSample * numChannels));
    const out = new Float32Array(numFrames);

    for (let i = 0; i < numFrames; i++) {
      let sum = 0;
      for (let ch = 0; ch < numChannels; ch++) {
        const pos = dataOffset + (i * numChannels + ch) * bytesPerSample;
        if (audioFormat === 3 && bitsPerSample === 32) sum += view.getFloat32(pos, true);
        else if (audioFormat === 1 && bitsPerSample === 16) sum += view.getInt16(pos, true) / 32768.0;
        else if (audioFormat === 1 && bitsPerSample === 24) {
          let val = view.getUint8(pos) | (view.getUint8(pos + 1) << 8) | (view.getUint8(pos + 2) << 16);
          if (val & 0x800000) val |= ~0xffffff;
          sum += val / 8388608.0;
        } else if (audioFormat === 1 && bitsPerSample === 32) sum += view.getInt32(pos, true) / 2147483648.0;
        else throw new Error(`Unsupported WAV encoding (format=${audioFormat}, bits=${bitsPerSample})`);
      }
      out[i] = sum / numChannels;
    }

    return { sampleRate: sr, samples: out };
  }

  function encodeWav16(samples, sr) {
    const n = samples.length;
    const buffer = new ArrayBuffer(44 + n * 2);
    const view = new DataView(buffer);
    const writeStr = (off, str) => {
      for (let i = 0; i < str.length; i++) view.setUint8(off + i, str.charCodeAt(i));
    };
    writeStr(0, "RIFF");
    view.setUint32(4, 36 + n * 2, true);
    writeStr(8, "WAVE");
    writeStr(12, "fmt ");
    view.setUint32(16, 16, true);
    view.setUint16(20, 1, true);
    view.setUint16(22, 1, true);
    view.setUint32(24, sr, true);
    view.setUint32(28, sr * 2, true);
    view.setUint16(32, 2, true);
    view.setUint16(34, 16, true);
    writeStr(36, "data");
    view.setUint32(40, n * 2, true);

    for (let i = 0; i < n; i++) {
      const s = Math.max(-1, Math.min(1, samples[i]));
      view.setInt16(44 + i * 2, s < 0 ? Math.round(s * 32768) : Math.round(s * 32767), true);
    }
    return new Blob([buffer], { type: "audio/wav" });
  }

  function ensureAudioCtx() {
    if (!audioCtx) {
      const AudioCtx = window.AudioContext || window.webkitAudioContext;
      audioCtx = new AudioCtx();
    }
    if (audioCtx.state === "suspended") audioCtx.resume();
    return audioCtx;
  }

  function getScaledPlaybackArrays() {
    const n = clearSamples.length;
    const clear = new Float32Array(n);
    const icmp = new Float32Array(n);
    const wdrc = new Float32Array(n);

    if (chkLevelMatch.checked) {
      const rmsClear = computeRms(clearSamples);
      const sIcmp = computeRms(icmpRawSamples) > 1e-12 ? rmsClear / computeRms(icmpRawSamples) : 1.0;
      const sWdrc = computeRms(wdrcRawSamples) > 1e-12 ? rmsClear / computeRms(wdrcRawSamples) : 1.0;

      const maxPeak = Math.max(
        computePeak(clearSamples),
        computePeak(icmpRawSamples) * sIcmp,
        computePeak(wdrcRawSamples) * sWdrc
      );
      const headroom = maxPeak > 0.95 ? 0.95 / maxPeak : 1.0;

      for (let i = 0; i < n; i++) {
        clear[i] = clearSamples[i] * headroom;
        icmp[i] = icmpRawSamples[i] * sIcmp * headroom;
        wdrc[i] = wdrcRawSamples[i] * sWdrc * headroom;
      }
    } else {
      const maxPeak = Math.max(
        computePeak(clearSamples),
        computePeak(icmpRawSamples),
        computePeak(wdrcRawSamples)
      );
      const headroom = maxPeak > 0.95 ? 0.95 / maxPeak : 1.0;
      for (let i = 0; i < n; i++) {
        clear[i] = clearSamples[i] * headroom;
        icmp[i] = icmpRawSamples[i] * headroom;
        wdrc[i] = wdrcRawSamples[i] * headroom;
      }
    }
    return { clear, icmp, wdrc };
  }

  function buildEnvelopes(clearArr, icmpArr, wdrcArr) {
    const bins = canvas.width;
    const step = clearArr.length / bins;
    const eC = new Float32Array(bins);
    const eI = new Float32Array(bins);
    const eW = new Float32Array(bins);
    let maxVal = 1e-6;

    for (let b = 0; b < bins; b++) {
      const s0 = Math.floor(b * step);
      const s1 = Math.min(clearArr.length, Math.floor((b + 1) * step));
      let pC = 0, pI = 0, pW = 0;
      for (let i = s0; i < s1; i++) {
        const aC = Math.abs(clearArr[i]);
        const aI = Math.abs(icmpArr[i]);
        const aW = Math.abs(wdrcArr[i]);
        if (aC > pC) pC = aC;
        if (aI > pI) pI = aI;
        if (aW > pW) pW = aW;
      }
      eC[b] = pC; eI[b] = pI; eW[b] = pW;
      if (pC > maxVal) maxVal = pC;
      if (pI > maxVal) maxVal = pI;
      if (pW > maxVal) maxVal = pW;
    }

    for (let b = 0; b < bins; b++) {
      eC[b] /= maxVal;
      eI[b] /= maxVal;
      eW[b] /= maxVal;
    }
    envClear = eC;
    envIcmp = eI;
    envWdrc = eW;
  }

  function rebuildAudioBuffers(preservePlayback = true) {
    if (!clearSamples || !icmpRawSamples || !wdrcRawSamples) return;
    const wasPlaying = isPlaying;
    const savedOffset = getCurrentTime();
    if (wasPlaying) stopSourcesOnly();

    const { clear, icmp, wdrc } = getScaledPlaybackArrays();
    buildEnvelopes(clear, icmp, wdrc);

    if (audioCtx) {
      clearPlayBuffer = audioCtx.createBuffer(1, clear.length, sampleRate);
      clearPlayBuffer.copyToChannel(clear, 0);
      icmpPlayBuffer = audioCtx.createBuffer(1, icmp.length, sampleRate);
      icmpPlayBuffer.copyToChannel(icmp, 0);
      wdrcPlayBuffer = audioCtx.createBuffer(1, wdrc.length, sampleRate);
      wdrcPlayBuffer.copyToChannel(wdrc, 0);
    } else {
      clearPlayBuffer = icmpPlayBuffer = wdrcPlayBuffer = null;
    }

    drawWaveform();
    drawIoCurve();
    updateTimeDisplay();

    if (preservePlayback && wasPlaying) {
      startPlayback(savedOffset);
    }
  }

  function runChaproProcessing() {
    if (!wasmModule || !clearSamples) return;
    setStatus("working", "Processing ICMP + WDRC…");

    const gainDb = parseFloat(rngGain.value);
    const inputSpl = parseFloat(rngSpl.value);
    const profile = parseInt(selProfile.value, 10);
    const delayMs = parseFloat(rngDelay.value);
    const ds = parseInt(selDs.value, 10);
    const useDouble = parseInt(selPrec.value, 10);
    const cr = parseFloat(rngCr.value);
    const atkMs = parseFloat(rngAtk.value);
    const relMs = parseFloat(rngRel.value);

    const n = clearSamples.length;
    const inPtr = wasmModule._malloc(n * 4);
    const outIcmpPtr = wasmModule._malloc(n * 4);
    const outWdrcPtr = wasmModule._malloc(n * 4);

    try {
      wasmModule.HEAPF32.set(clearSamples, inPtr >> 2);

      const t0 = performance.now();
      const ncIcmp = wasmModule._wasm_process_icmp(
        inPtr, outIcmpPtr, n, sampleRate, inputSpl, gainDb, delayMs, ds, useDouble, profile
      );
      const tIcmpMs = performance.now() - t0;
      if (ncIcmp <= 0) throw new Error(`CHAPRO ICMP error ${ncIcmp}`);

      const t1 = performance.now();
      const ncWdrc = wasmModule._wasm_process_wdrc(
        inPtr, outWdrcPtr, n, sampleRate, inputSpl, gainDb, atkMs, relMs, cr, profile
      );
      const tWdrcMs = performance.now() - t1;
      if (ncWdrc <= 0) throw new Error(`CHAPRO WDRC error ${ncWdrc}`);

      icmpRawSamples = new Float32Array(n);
      icmpRawSamples.set(wasmModule.HEAPF32.subarray(outIcmpPtr >> 2, (outIcmpPtr >> 2) + n));

      wdrcRawSamples = new Float32Array(n);
      wdrcRawSamples.set(wasmModule.HEAPF32.subarray(outWdrcPtr >> 2, (outWdrcPtr >> 2) + n));

      // Telemetry
      const durSec = n / sampleRate;
      const rmsIn = computeRms(clearSamples);
      const gIcmp = 20 * Math.log10(Math.max(computeRms(icmpRawSamples), 1e-20) / Math.max(rmsIn, 1e-20));
      const gWdrc = 20 * Math.log10(Math.max(computeRms(wdrcRawSamples), 1e-20) / Math.max(rmsIn, 1e-20));
      const drIn = frameDynamicRangeDb(clearSamples, sampleRate);
      const drIcmp = frameDynamicRangeDb(icmpRawSamples, sampleRate);
      const drWdrc = frameDynamicRangeDb(wdrcRawSamples, sampleRate);

      metIcmp.textContent = `${gIcmp >= 0 ? "+" : ""}${gIcmp.toFixed(1)} dB | ${drIn.toFixed(1)}→${drIcmp.toFixed(1)} dB`;
      metWdrc.textContent = `${gWdrc >= 0 ? "+" : ""}${gWdrc.toFixed(1)} dB | ${drIn.toFixed(1)}→${drWdrc.toFixed(1)} dB`;
      metSpeed.textContent = `${(durSec / Math.max(tIcmpMs / 1000, 1e-4)).toFixed(0)}× / ${(durSec / Math.max(tWdrcMs / 1000, 1e-4)).toFixed(0)}× RT`;

      rebuildAudioBuffers(true);
      setStatus("ready", "Ready");
    } catch (err) {
      console.error(err);
      setStatus("error", `Processing error: ${err.message}`);
    } finally {
      wasmModule._free(inPtr);
      wasmModule._free(outIcmpPtr);
      wasmModule._free(outWdrcPtr);
    }
  }

  function getDuration() {
    return clearSamples ? clearSamples.length / sampleRate : 0;
  }

  function getCurrentTime() {
    const dur = getDuration();
    if (!dur) return 0;
    if (!isPlaying || !audioCtx) return Math.min(playbackOffset, dur);
    const t = playbackOffset + (audioCtx.currentTime - playbackStartCtxTime);
    return chkLoop.checked ? (t % dur) : Math.min(t, dur);
  }

  function stopSourcesOnly() {
    for (const src of [srcClear, srcIcmp, srcWdrc]) {
      if (src) {
        try { src.onended = null; src.stop(); src.disconnect(); } catch (_) {}
      }
    }
    for (const g of [gainClear, gainIcmp, gainWdrc]) {
      if (g) {
        try { g.disconnect(); } catch (_) {}
      }
    }
    srcClear = srcIcmp = srcWdrc = null;
    gainClear = gainIcmp = gainWdrc = null;
    isPlaying = false;
    if (rafId) {
      cancelAnimationFrame(rafId);
      rafId = null;
    }
  }

  function startPlayback(offsetSec) {
    if (!clearSamples || !icmpRawSamples || !wdrcRawSamples) return;
    const ctx = ensureAudioCtx();
    if (!clearPlayBuffer || !icmpPlayBuffer || !wdrcPlayBuffer) {
      const { clear, icmp, wdrc } = getScaledPlaybackArrays();
      clearPlayBuffer = ctx.createBuffer(1, clear.length, sampleRate);
      clearPlayBuffer.copyToChannel(clear, 0);
      icmpPlayBuffer = ctx.createBuffer(1, icmp.length, sampleRate);
      icmpPlayBuffer.copyToChannel(icmp, 0);
      wdrcPlayBuffer = ctx.createBuffer(1, wdrc.length, sampleRate);
      wdrcPlayBuffer.copyToChannel(wdrc, 0);
    }

    stopSourcesOnly();

    const dur = getDuration();
    playbackOffset = (offsetSec >= dur - 0.01) ? 0 : Math.max(0, offsetSec);

    srcClear = ctx.createBufferSource();
    srcIcmp = ctx.createBufferSource();
    srcWdrc = ctx.createBufferSource();
    srcClear.buffer = clearPlayBuffer;
    srcIcmp.buffer = icmpPlayBuffer;
    srcWdrc.buffer = wdrcPlayBuffer;
    srcClear.loop = srcIcmp.loop = srcWdrc.loop = chkLoop.checked;

    gainClear = ctx.createGain();
    gainIcmp = ctx.createGain();
    gainWdrc = ctx.createGain();
    gainClear.gain.value = mode === "clear" ? 1.0 : 0.0;
    gainIcmp.gain.value = mode === "icmp" ? 1.0 : 0.0;
    gainWdrc.gain.value = mode === "wdrc" ? 1.0 : 0.0;

    srcClear.connect(gainClear).connect(ctx.destination);
    srcIcmp.connect(gainIcmp).connect(ctx.destination);
    srcWdrc.connect(gainWdrc).connect(ctx.destination);

    const startAt = ctx.currentTime + 0.01;
    srcClear.start(startAt, playbackOffset);
    srcIcmp.start(startAt, playbackOffset);
    srcWdrc.start(startAt, playbackOffset);
    playbackStartCtxTime = startAt;
    isPlaying = true;
    btnPlay.textContent = "Pause";

    srcClear.onended = () => {
      if (isPlaying && !chkLoop.checked) {
        playbackOffset = 0;
        stopSourcesOnly();
        btnPlay.textContent = "Play";
        updateTimeDisplay();
        drawWaveform();
      }
    };

    const tick = () => {
      if (!isPlaying) return;
      updateTimeDisplay();
      drawWaveform();
      rafId = requestAnimationFrame(tick);
    };
    rafId = requestAnimationFrame(tick);
  }

  function pausePlayback() {
    if (!isPlaying) return;
    playbackOffset = getCurrentTime();
    stopSourcesOnly();
    btnPlay.textContent = "Play";
    updateTimeDisplay();
    drawWaveform();
  }

  function setMode(nextMode) {
    mode = nextMode;
    btnClear.classList.toggle("active-clear", mode === "clear");
    btnIcmp.classList.toggle("active-icmp", mode === "icmp");
    btnWdrc.classList.toggle("active-wdrc", mode === "wdrc");

    const dlLabel = mode === "wdrc" ? "Download WDRC WAV" : "Download ICMP WAV";
    btnDownload.textContent = dlLabel;

    if (isPlaying && audioCtx && gainClear && gainIcmp && gainWdrc) {
      const now = audioCtx.currentTime;
      for (const [gn, active] of [[gainClear, mode === "clear"], [gainIcmp, mode === "icmp"], [gainWdrc, mode === "wdrc"]]) {
        gn.gain.cancelScheduledValues(now);
        gn.gain.setValueAtTime(gn.gain.value, now);
        gn.gain.linearRampToValueAtTime(active ? 1.0 : 0.0, now + 0.02);
      }
    }
    drawWaveform();
    drawIoCurve();
  }

  function updateTimeDisplay() {
    timeReadout.textContent = `${formatTime(getCurrentTime())} / ${formatTime(getDuration())}`;
  }

  function drawWaveform() {
    const w = canvas.width;
    const h = canvas.height;
    const mid = h / 2;
    ctx2d.clearRect(0, 0, w, h);
    ctx2d.fillStyle = "#0f172a";
    ctx2d.fillRect(0, 0, w, h);

    ctx2d.strokeStyle = "rgba(148, 163, 184, 0.2)";
    ctx2d.beginPath();
    ctx2d.moveTo(0, mid);
    ctx2d.lineTo(w, mid);
    ctx2d.stroke();

    if (!envClear || !envIcmp || !envWdrc) return;

    const drawEnv = (env, color) => {
      ctx2d.fillStyle = color;
      for (let x = 0; x < w; x++) {
        const amp = env[x] * (h * 0.44);
        if (amp > 0.5) ctx2d.fillRect(x, mid - amp, 1, amp * 2);
      }
    };

    const traces = [
      ["clear", envClear, "rgba(96, 165, 250, 0.90)", "rgba(96, 165, 250, 0.20)"],
      ["icmp",  envIcmp,  "rgba(45, 212, 191, 0.92)", "rgba(45, 212, 191, 0.20)"],
      ["wdrc",  envWdrc,  "rgba(167, 139, 250, 0.92)", "rgba(167, 139, 250, 0.20)"],
    ];
    for (const [k, env, , bgColor] of traces) {
      if (k !== mode) drawEnv(env, bgColor);
    }
    for (const [k, env, fgColor] of traces) {
      if (k === mode) drawEnv(env, fgColor);
    }

    const dur = getDuration();
    if (dur > 0) {
      const px = (getCurrentTime() / dur) * w;
      ctx2d.fillStyle = "#f8fafc";
      ctx2d.fillRect(px - 1, 0, 2, h);
    }
  }

  function updateReadouts() {
    valGain.textContent = `${rngGain.value} dB`;
    valSpl.textContent = `${rngSpl.value} dB SPL`;
    valDelay.textContent = `${parseFloat(rngDelay.value).toFixed(1)} ms`;
    valCr.textContent = `${parseFloat(rngCr.value).toFixed(1)} : 1`;
    valAtk.textContent = `${rngAtk.value} ms`;
    valRel.textContent = `${rngRel.value} ms`;
  }

  function scheduleReprocess() {
    updateReadouts();
    drawIoCurve();
    if (reprocessTimer) clearTimeout(reprocessTimer);
    reprocessTimer = setTimeout(() => runChaproProcessing(), 130);
  }

  function enableUi() {
    for (const el of [btnClear, btnIcmp, btnWdrc, btnPlay, btnRestart, btnUpload, btnDownload]) {
      el.disabled = false;
    }
  }

  async function loadAudioFromBuffer(arrayBuffer, fileName) {
    pausePlayback();
    const parsed = parseWavArrayBuffer(arrayBuffer);
    sampleRate = parsed.sampleRate;
    clearSamples = parsed.samples;
    currentFileName = fileName;
    playbackOffset = 0;
    clipLabel.textContent = `${fileName} (${(clearSamples.length / sampleRate).toFixed(1)} s @ ${(sampleRate / 1000).toFixed(1)} kHz)`;
    runChaproProcessing();
  }

  // Event listeners
  btnClear.addEventListener("click", () => setMode("clear"));
  btnIcmp.addEventListener("click", () => setMode("icmp"));
  btnWdrc.addEventListener("click", () => setMode("wdrc"));

  btnPlay.addEventListener("click", () => {
    if (isPlaying) pausePlayback();
    else startPlayback(playbackOffset);
  });

  btnRestart.addEventListener("click", () => {
    playbackOffset = 0;
    if (isPlaying) startPlayback(0);
    else { updateTimeDisplay(); drawWaveform(); }
  });

  chkLevelMatch.addEventListener("change", () => rebuildAudioBuffers(true));
  chkLoop.addEventListener("change", () => {
    for (const src of [srcClear, srcIcmp, srcWdrc]) {
      if (src) src.loop = chkLoop.checked;
    }
  });

  canvas.addEventListener("click", (ev) => {
    const dur = getDuration();
    if (!dur) return;
    const rect = canvas.getBoundingClientRect();
    const frac = Math.max(0, Math.min(1, (ev.clientX - rect.left) / rect.width));
    playbackOffset = frac * dur;
    if (isPlaying) startPlayback(playbackOffset);
    else { updateTimeDisplay(); drawWaveform(); }
  });

  [rngGain, rngSpl, rngDelay, rngCr, rngAtk, rngRel].forEach((el) => el.addEventListener("input", scheduleReprocess));
  [selProfile, selDs, selPrec].forEach((el) => el.addEventListener("change", scheduleReprocess));

  document.querySelectorAll(".preset-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      rngGain.value = btn.dataset.gain;
      rngSpl.value = btn.dataset.spl;
      selProfile.value = btn.dataset.profile;
      rngCr.value = btn.dataset.cr;
      scheduleReprocess();
    });
  });

  btnUpload.addEventListener("click", () => fileInput.click());
  fileInput.addEventListener("change", async () => {
    const file = fileInput.files && fileInput.files[0];
    if (!file) return;
    try {
      setStatus("working", `Loading ${file.name}…`);
      await loadAudioFromBuffer(await file.arrayBuffer(), file.name);
    } catch (err) {
      console.error(err);
      setStatus("error", err.message);
    } finally {
      fileInput.value = "";
    }
  });

  btnDownload.addEventListener("click", () => {
    if (!icmpRawSamples || !wdrcRawSamples) return;
    const { icmp, wdrc } = getScaledPlaybackArrays();
    const isWdrc = mode === "wdrc";
    const blob = encodeWav16(isWdrc ? wdrc : icmp, sampleRate);
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    const base = currentFileName.replace(/\.wav$/i, "");
    a.href = url;
    a.download = `${base}_${isWdrc ? "wdrc" : "icmp"}_${rngGain.value}dB.wav`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  });

  // Keyboard shortcuts: Space = Play/Pause, A/1 = Clear, B/2 = ICMP, C/3 = WDRC
  document.addEventListener("keydown", (ev) => {
    if (ev.target && ["INPUT", "SELECT", "TEXTAREA"].includes(ev.target.tagName)) return;
    if (ev.code === "Space") {
      ev.preventDefault();
      if (!btnPlay.disabled) btnPlay.click();
    } else if (ev.key === "a" || ev.key === "A" || ev.key === "1") {
      if (!btnClear.disabled) setMode("clear");
    } else if (ev.key === "b" || ev.key === "B" || ev.key === "2") {
      if (!btnIcmp.disabled) setMode("icmp");
    } else if (ev.key === "c" || ev.key === "C" || ev.key === "3") {
      if (!btnWdrc.disabled) setMode("wdrc");
    }
  });

  async function init() {
    try {
      updateReadouts();
      drawIoCurve();
      if (typeof createChapro !== "function") {
        throw new Error("chapro.js failed to load");
      }
      setStatus("working", "Loading CHAPRO WebAssembly…");
      wasmModule = await createChapro();
      const ver = wasmModule.ccall("cha_version", "string", [], []);
      metVersion.textContent = ver.replace(/^CHAPro version\s*/i, "v");

      setStatus("working", "Fetching carrots.wav…");
      const resp = await fetch("carrots.wav");
      if (!resp.ok) throw new Error(`Could not load carrots.wav (HTTP ${resp.status})`);
      const wavBuf = await resp.arrayBuffer();

      enableUi();
      setMode("clear");
      await loadAudioFromBuffer(wavBuf, "carrots.wav");
    } catch (err) {
      console.error(err);
      setStatus("error", err.message);
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
