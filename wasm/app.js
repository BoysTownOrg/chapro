(() => {
  "use strict";

  // DOM elements
  const statusBadge = document.getElementById("statusBadge");
  const statusText = document.getElementById("statusText");
  const btnClear = document.getElementById("btnClear");
  const btnIcmp = document.getElementById("btnIcmp");
  const btnPlay = document.getElementById("btnPlay");
  const btnRestart = document.getElementById("btnRestart");
  const btnUpload = document.getElementById("btnUpload");
  const btnDownload = document.getElementById("btnDownload");
  const fileInput = document.getElementById("fileInput");
  const chkLevelMatch = document.getElementById("chkLevelMatch");
  const chkLoop = document.getElementById("chkLoop");
  const timeReadout = document.getElementById("timeReadout");
  const clipLabel = document.getElementById("clipLabel");
  const canvas = document.getElementById("waveform");
  const ctx2d = canvas.getContext("2d");

  const rngGain = document.getElementById("rngGain");
  const rngSpl = document.getElementById("rngSpl");
  const rngDelay = document.getElementById("rngDelay");
  const selDs = document.getElementById("selDs");
  const selPrec = document.getElementById("selPrec");
  const valGain = document.getElementById("valGain");
  const valSpl = document.getElementById("valSpl");
  const valDelay = document.getElementById("valDelay");

  const metVersion = document.getElementById("metVersion");
  const metBands = document.getElementById("metBands");
  const metGain = document.getElementById("metGain");
  const metDr = document.getElementById("metDr");
  const metSpeed = document.getElementById("metSpeed");

  // Application state
  let wasmModule = null;
  let audioCtx = null;
  let sampleRate = 24000;
  let clearSamples = null;       // Float32Array (raw input, normalized [-1, 1])
  let icmpRawSamples = null;     // Float32Array (raw Wasm output preserving insertion gain)
  let clearPlayBuffer = null;    // AudioBuffer
  let icmpPlayBuffer = null;     // AudioBuffer
  let currentFileName = "carrots.wav";

  // Synchronized A/B playback state
  let mode = "clear";            // "clear" | "icmp"
  let isPlaying = false;
  let playbackOffset = 0;        // seconds
  let playbackStartCtxTime = 0;
  let srcClear = null;
  let srcIcmp = null;
  let gainClear = null;
  let gainIcmp = null;
  let rafId = null;
  let reprocessTimer = null;

  // Cached waveform peaks for fast canvas rendering
  let envClear = null;
  let envIcmp = null;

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

  // Parse PCM WAV directly so exact sample rate (e.g. 24000 Hz) is preserved without resampling
  function parseWavArrayBuffer(arrayBuffer) {
    const view = new DataView(arrayBuffer);
    if (view.byteLength < 44) throw new Error("WAV file too small");
    const riff = String.fromCharCode(view.getUint8(0), view.getUint8(1), view.getUint8(2), view.getUint8(3));
    const wave = String.fromCharCode(view.getUint8(8), view.getUint8(9), view.getUint8(10), view.getUint8(11));
    if (riff !== "RIFF" || wave !== "WAVE") {
      throw new Error("Unsupported file format (expected PCM WAV)");
    }

    let audioFormat = 1;
    let numChannels = 1;
    let sr = 24000;
    let bitsPerSample = 16;
    let dataOffset = -1;
    let dataSize = 0;

    let offset = 12;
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
        if (audioFormat === 3 && bitsPerSample === 32) {
          sum += view.getFloat32(pos, true);
        } else if (audioFormat === 1 && bitsPerSample === 16) {
          sum += view.getInt16(pos, true) / 32768.0;
        } else if (audioFormat === 1 && bitsPerSample === 24) {
          let val = view.getUint8(pos) | (view.getUint8(pos + 1) << 8) | (view.getUint8(pos + 2) << 16);
          if (val & 0x800000) val |= ~0xffffff;
          sum += val / 8388608.0;
        } else if (audioFormat === 1 && bitsPerSample === 32) {
          sum += view.getInt32(pos, true) / 2147483648.0;
        } else {
          throw new Error(`Unsupported WAV encoding (format=${audioFormat}, bits=${bitsPerSample})`);
        }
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
    if (audioCtx.state === "suspended") {
      audioCtx.resume();
    }
    return audioCtx;
  }

  function getScaledPlaybackArrays() {
    const clear = new Float32Array(clearSamples.length);
    const icmp = new Float32Array(icmpRawSamples.length);

    if (chkLevelMatch.checked) {
      // Match compressed RMS to clear speech RMS, then apply identical safe headroom to both
      const rmsClear = computeRms(clearSamples);
      const rmsIcmp = computeRms(icmpRawSamples);
      const matchScale = rmsIcmp > 1e-12 ? rmsClear / rmsIcmp : 1.0;

      let maxPeak = Math.max(computePeak(clearSamples), computePeak(icmpRawSamples) * matchScale);
      const headroom = maxPeak > 0.95 ? 0.95 / maxPeak : 1.0;

      for (let i = 0; i < clear.length; i++) {
        clear[i] = clearSamples[i] * headroom;
        icmp[i] = icmpRawSamples[i] * matchScale * headroom;
      }
    } else {
      // Preserve relative insertion gain while preventing digital clipping on either stream
      const maxPeak = Math.max(computePeak(clearSamples), computePeak(icmpRawSamples));
      const headroom = maxPeak > 0.95 ? 0.95 / maxPeak : 1.0;
      for (let i = 0; i < clear.length; i++) {
        clear[i] = clearSamples[i] * headroom;
        icmp[i] = icmpRawSamples[i] * headroom;
      }
    }
    return { clear, icmp };
  }

  function buildEnvelopes(clearArr, icmpArr) {
    const bins = canvas.width;
    const step = clearArr.length / bins;
    const eC = new Float32Array(bins);
    const eI = new Float32Array(bins);
    let maxVal = 1e-6;

    for (let b = 0; b < bins; b++) {
      const s0 = Math.floor(b * step);
      const s1 = Math.min(clearArr.length, Math.floor((b + 1) * step));
      let pC = 0;
      let pI = 0;
      for (let i = s0; i < s1; i++) {
        const aC = Math.abs(clearArr[i]);
        const aI = Math.abs(icmpArr[i]);
        if (aC > pC) pC = aC;
        if (aI > pI) pI = aI;
      }
      eC[b] = pC;
      eI[b] = pI;
      if (pC > maxVal) maxVal = pC;
      if (pI > maxVal) maxVal = pI;
    }

    for (let b = 0; b < bins; b++) {
      eC[b] /= maxVal;
      eI[b] /= maxVal;
    }
    envClear = eC;
    envIcmp = eI;
  }

  function rebuildAudioBuffers(preservePlayback = true) {
    if (!clearSamples || !icmpRawSamples) return;
    const wasPlaying = isPlaying;
    const savedOffset = getCurrentTime();
    if (wasPlaying) stopSourcesOnly();

    const { clear, icmp } = getScaledPlaybackArrays();
    buildEnvelopes(clear, icmp);

    if (audioCtx) {
      clearPlayBuffer = audioCtx.createBuffer(1, clear.length, sampleRate);
      clearPlayBuffer.copyToChannel(clear, 0);
      icmpPlayBuffer = audioCtx.createBuffer(1, icmp.length, sampleRate);
      icmpPlayBuffer.copyToChannel(icmp, 0);
    } else {
      clearPlayBuffer = null;
      icmpPlayBuffer = null;
    }

    drawWaveform();
    updateTimeDisplay();

    if (preservePlayback && wasPlaying) {
      startPlayback(savedOffset);
    }
  }

  function runChaproIcmp() {
    if (!wasmModule || !clearSamples) return;
    setStatus("working", "Processing with CHAPRO Wasm…");

    const gainDb = parseFloat(rngGain.value);
    const inputSpl = parseFloat(rngSpl.value);
    const delayMs = parseFloat(rngDelay.value);
    const ds = parseInt(selDs.value, 10);
    const useDouble = parseInt(selPrec.value, 10);

    const n = clearSamples.length;
    const inPtr = wasmModule._malloc(n * 4);
    const outPtr = wasmModule._malloc(n * 4);

    try {
      wasmModule.HEAPF32.set(clearSamples, inPtr >> 2);
      const t0 = performance.now();
      const nc = wasmModule._wasm_process_icmp(
        inPtr, outPtr, n, sampleRate, inputSpl, gainDb, delayMs, ds, useDouble
      );
      const elapsedMs = performance.now() - t0;

      if (nc <= 0) {
        throw new Error(`CHAPRO returned error code ${nc}`);
      }

      icmpRawSamples = new Float32Array(n);
      icmpRawSamples.set(wasmModule.HEAPF32.subarray(outPtr >> 2, (outPtr >> 2) + n));

      // Compute telemetry
      const durSec = n / sampleRate;
      const speedRatio = durSec / Math.max(elapsedMs / 1000, 1e-4);
      const rmsIn = computeRms(clearSamples);
      const rmsOut = computeRms(icmpRawSamples);
      const insGainDb = 20 * Math.log10(Math.max(rmsOut, 1e-20) / Math.max(rmsIn, 1e-20));
      const drIn = frameDynamicRangeDb(clearSamples, sampleRate);
      const drOut = frameDynamicRangeDb(icmpRawSamples, sampleRate);

      metBands.textContent = `${nc} bands (${useDouble ? "f64" : "f32"})`;
      metGain.textContent = `${insGainDb >= 0 ? "+" : ""}${insGainDb.toFixed(1)} dB`;
      metDr.textContent = `${drIn.toFixed(1)} → ${drOut.toFixed(1)} dB`;
      metSpeed.textContent = `${elapsedMs.toFixed(0)} ms (${speedRatio.toFixed(1)}× RT)`;

      rebuildAudioBuffers(true);
      setStatus("ready", "Ready");
    } catch (err) {
      console.error(err);
      setStatus("error", `Processing error: ${err.message}`);
    } finally {
      wasmModule._free(inPtr);
      wasmModule._free(outPtr);
    }
  }

  function getDuration() {
    return clearSamples ? clearSamples.length / sampleRate : 0;
  }

  function getCurrentTime() {
    const dur = getDuration();
    if (!dur) return 0;
    if (!isPlaying || !audioCtx) return Math.min(playbackOffset, dur);
    const elapsed = audioCtx.currentTime - playbackStartCtxTime;
    const t = playbackOffset + elapsed;
    return chkLoop.checked ? (t % dur) : Math.min(t, dur);
  }

  function stopSourcesOnly() {
    if (srcClear) {
      try { srcClear.onended = null; srcClear.stop(); srcClear.disconnect(); } catch (_) {}
      srcClear = null;
    }
    if (srcIcmp) {
      try { srcIcmp.onended = null; srcIcmp.stop(); srcIcmp.disconnect(); } catch (_) {}
      srcIcmp = null;
    }
    if (gainClear) {
      try { gainClear.disconnect(); } catch (_) {}
      gainClear = null;
    }
    if (gainIcmp) {
      try { gainIcmp.disconnect(); } catch (_) {}
      gainIcmp = null;
    }
    isPlaying = false;
    if (rafId) {
      cancelAnimationFrame(rafId);
      rafId = null;
    }
  }

  function startPlayback(offsetSec) {
    if (!clearSamples || !icmpRawSamples) return;
    const ctx = ensureAudioCtx();
    if (!clearPlayBuffer || !icmpPlayBuffer) {
      const { clear, icmp } = getScaledPlaybackArrays();
      clearPlayBuffer = ctx.createBuffer(1, clear.length, sampleRate);
      clearPlayBuffer.copyToChannel(clear, 0);
      icmpPlayBuffer = ctx.createBuffer(1, icmp.length, sampleRate);
      icmpPlayBuffer.copyToChannel(icmp, 0);
    }

    stopSourcesOnly();

    const dur = getDuration();
    playbackOffset = (offsetSec >= dur - 0.01) ? 0 : Math.max(0, offsetSec);

    srcClear = ctx.createBufferSource();
    srcIcmp = ctx.createBufferSource();
    srcClear.buffer = clearPlayBuffer;
    srcIcmp.buffer = icmpPlayBuffer;
    srcClear.loop = chkLoop.checked;
    srcIcmp.loop = chkLoop.checked;

    gainClear = ctx.createGain();
    gainIcmp = ctx.createGain();
    gainClear.gain.value = mode === "clear" ? 1.0 : 0.0;
    gainIcmp.gain.value = mode === "icmp" ? 1.0 : 0.0;

    srcClear.connect(gainClear).connect(ctx.destination);
    srcIcmp.connect(gainIcmp).connect(ctx.destination);

    const startAt = ctx.currentTime + 0.01;
    srcClear.start(startAt, playbackOffset);
    srcIcmp.start(startAt, playbackOffset);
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

    // Smooth 20 ms crossfade if currently playing
    if (isPlaying && audioCtx && gainClear && gainIcmp) {
      const now = audioCtx.currentTime;
      gainClear.gain.cancelScheduledValues(now);
      gainIcmp.gain.cancelScheduledValues(now);
      gainClear.gain.setValueAtTime(gainClear.gain.value, now);
      gainIcmp.gain.setValueAtTime(gainIcmp.gain.value, now);
      gainClear.gain.linearRampToValueAtTime(mode === "clear" ? 1.0 : 0.0, now + 0.02);
      gainIcmp.gain.linearRampToValueAtTime(mode === "icmp" ? 1.0 : 0.0, now + 0.02);
    }
    drawWaveform();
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

    // Center line
    ctx2d.strokeStyle = "rgba(148, 163, 184, 0.2)";
    ctx2d.beginPath();
    ctx2d.moveTo(0, mid);
    ctx2d.lineTo(w, mid);
    ctx2d.stroke();

    if (!envClear || !envIcmp) return;

    const drawEnv = (env, color) => {
      ctx2d.fillStyle = color;
      for (let x = 0; x < w; x++) {
        const amp = env[x] * (h * 0.44);
        if (amp > 0.5) {
          ctx2d.fillRect(x, mid - amp, 1, amp * 2);
        }
      }
    };

    // Draw inactive trace softly behind active trace
    if (mode === "clear") {
      drawEnv(envIcmp, "rgba(45, 212, 191, 0.28)");
      drawEnv(envClear, "rgba(96, 165, 250, 0.90)");
    } else {
      drawEnv(envClear, "rgba(96, 165, 250, 0.28)");
      drawEnv(envIcmp, "rgba(45, 212, 191, 0.92)");
    }

    // Playhead
    const dur = getDuration();
    if (dur > 0) {
      const px = (getCurrentTime() / dur) * w;
      ctx2d.fillStyle = "#f8fafc";
      ctx2d.fillRect(px - 1, 0, 2, h);
    }
  }

  function scheduleReprocess() {
    valGain.textContent = `${rngGain.value} dB`;
    valSpl.textContent = `${rngSpl.value} dB SPL`;
    valDelay.textContent = `${parseFloat(rngDelay.value).toFixed(1)} ms`;

    if (reprocessTimer) clearTimeout(reprocessTimer);
    reprocessTimer = setTimeout(() => {
      runChaproIcmp();
    }, 120);
  }

  function enableUi() {
    btnClear.disabled = false;
    btnIcmp.disabled = false;
    btnPlay.disabled = false;
    btnRestart.disabled = false;
    btnUpload.disabled = false;
    btnDownload.disabled = false;
  }

  async function loadAudioFromBuffer(arrayBuffer, fileName) {
    pausePlayback();
    const parsed = parseWavArrayBuffer(arrayBuffer);
    sampleRate = parsed.sampleRate;
    clearSamples = parsed.samples;
    currentFileName = fileName;
    playbackOffset = 0;
    clipLabel.textContent = `Passage: ${fileName} (${(clearSamples.length / sampleRate).toFixed(1)} s @ ${(sampleRate / 1000).toFixed(1)} kHz)`;
    runChaproIcmp();
  }

  // Event listeners
  btnClear.addEventListener("click", () => setMode("clear"));
  btnIcmp.addEventListener("click", () => setMode("icmp"));

  btnPlay.addEventListener("click", () => {
    if (isPlaying) pausePlayback();
    else startPlayback(playbackOffset);
  });

  btnRestart.addEventListener("click", () => {
    playbackOffset = 0;
    if (isPlaying) startPlayback(0);
    else {
      updateTimeDisplay();
      drawWaveform();
    }
  });

  chkLevelMatch.addEventListener("change", () => rebuildAudioBuffers(true));
  chkLoop.addEventListener("change", () => {
    if (srcClear) srcClear.loop = chkLoop.checked;
    if (srcIcmp) srcIcmp.loop = chkLoop.checked;
  });

  canvas.addEventListener("click", (ev) => {
    const dur = getDuration();
    if (!dur) return;
    const rect = canvas.getBoundingClientRect();
    const frac = Math.max(0, Math.min(1, (ev.clientX - rect.left) / rect.width));
    const targetSec = frac * dur;
    playbackOffset = targetSec;
    if (isPlaying) startPlayback(targetSec);
    else {
      updateTimeDisplay();
      drawWaveform();
    }
  });

  [rngGain, rngSpl, rngDelay].forEach((el) => el.addEventListener("input", scheduleReprocess));
  [selDs, selPrec].forEach((el) => el.addEventListener("change", scheduleReprocess));

  document.querySelectorAll(".preset-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      rngGain.value = btn.dataset.gain;
      rngSpl.value = btn.dataset.spl;
      scheduleReprocess();
    });
  });

  btnUpload.addEventListener("click", () => fileInput.click());
  fileInput.addEventListener("change", async () => {
    const file = fileInput.files && fileInput.files[0];
    if (!file) return;
    try {
      setStatus("working", `Loading ${file.name}…`);
      const buf = await file.arrayBuffer();
      await loadAudioFromBuffer(buf, file.name);
    } catch (err) {
      console.error(err);
      setStatus("error", err.message);
    } finally {
      fileInput.value = "";
    }
  });

  btnDownload.addEventListener("click", () => {
    if (!icmpRawSamples) return;
    const { icmp } = getScaledPlaybackArrays();
    const blob = encodeWav16(icmp, sampleRate);
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    const base = currentFileName.replace(/\.wav$/i, "");
    a.href = url;
    a.download = `${base}_icmp_${rngGain.value}dB.wav`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  });

  // Keyboard shortcuts: Space = Play/Pause, A/1 = Clear Speech, B/2 = Instantaneous Compression
  document.addEventListener("keydown", (ev) => {
    if (ev.target && ["INPUT", "SELECT", "TEXTAREA"].includes(ev.target.tagName)) return;
    if (ev.code === "Space") {
      ev.preventDefault();
      if (!btnPlay.disabled) btnPlay.click();
    } else if (ev.key === "a" || ev.key === "A" || ev.key === "1") {
      if (!btnClear.disabled) setMode("clear");
    } else if (ev.key === "b" || ev.key === "B" || ev.key === "2") {
      if (!btnIcmp.disabled) setMode("icmp");
    }
  });

  // Initialize on page load
  async function init() {
    try {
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
      await loadAudioFromBuffer(wavBuf, "carrots.wav");
    } catch (err) {
      console.error(err);
      setStatus("error", err.message);
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
