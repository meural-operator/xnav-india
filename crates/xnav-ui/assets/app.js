(() => {
  "use strict";
  const $ = (id) => document.getElementById(id);

  // Theme-aware aerospace palettes (Obsidian Dark & Swiss Daylight Light)
  const PALETTES = {
    dark: {
      isLight: false,
      bg: "#06080c",
      grid: "rgba(148, 163, 184, 0.11)",
      zeroLine: "rgba(148, 163, 184, 0.28)",
      axis: "rgba(148, 163, 184, 0.34)",
      ink: "#f1f5f9",
      ink2: "#94a3b8",
      ink3: "#64748b",
      cyan: "#38bdf8",
      emerald: "#10b981",
      amber: "#f59e0b",
      crimson: "#ef4444",
      cyanArea: "rgba(56, 189, 248, 0.14)",
      cyanErr: "rgba(56, 189, 248, 0.45)",
      cyanRing: "rgba(56, 189, 248, 0.45)",
      cyanTrack: "rgba(56, 189, 248, 0.12)",
      ukfArea: "rgba(56, 189, 248, 0.08)",
      ukfLine: "rgba(56, 189, 248, 0.58)",
      gapFill: "rgba(148, 163, 184, 0.07)",
      gapText: "rgba(148, 163, 184, 0.46)",
      hoverLine: "rgba(241, 245, 249, 0.48)",
      hoverDot: "#ffffff",
      orbitRing: "rgba(148, 163, 184, 0.13)",
      triad: "rgba(148, 163, 184, 0.24)",
      initBack: "rgba(245, 158, 11, 0.45)",
      initFront: "rgba(245, 158, 11, 0.82)",
      truthBack: "rgba(16, 185, 129, 0.55)",
      estBack: "rgba(56, 189, 248, 0.58)",
      earthStops: ["#1e3a5f", "#0d1b2e", "#050a14"],
      earthLimb: "rgba(56, 189, 248, 0.42)",
      earthGrid: "rgba(56, 189, 248, 0.15)",
      sunStops: ["#fef9c3", "#f59e0b", "rgba(120, 53, 15, 0.9)"],
      sunLimb: "rgba(251, 191, 36, 0.65)",
      losLine: "rgba(241, 245, 249, 0.78)",
      scStroke: "#ffffff",
      handleFill: "#0c1017",
      handleStroke: "#ffffff",
      handleInk: "#ffffff",
      skyFill: "#0a0f1a",
      skyGrid: "rgba(148, 163, 184, 0.16)",
      skyArc: "rgba(56, 189, 248, 0.36)",
      skyInactiveDot: "#8fa3be",
      skyInactiveText: "#9fb2cc",
    },
    light: {
      isLight: true,
      bg: "#fafbfd",
      grid: "rgba(15, 23, 42, 0.085)",
      zeroLine: "rgba(15, 23, 42, 0.28)",
      axis: "rgba(15, 23, 42, 0.34)",
      ink: "#0f172a",
      ink2: "#334155",
      ink3: "#64748b",
      cyan: "#0284c7",
      emerald: "#059669",
      amber: "#d97706",
      crimson: "#dc2626",
      cyanArea: "rgba(2, 132, 199, 0.12)",
      cyanErr: "rgba(2, 132, 199, 0.45)",
      cyanRing: "rgba(2, 132, 199, 0.42)",
      cyanTrack: "rgba(2, 132, 199, 0.11)",
      ukfArea: "rgba(2, 132, 199, 0.085)",
      ukfLine: "rgba(2, 132, 199, 0.65)",
      gapFill: "rgba(15, 23, 42, 0.06)",
      gapText: "rgba(51, 65, 85, 0.62)",
      hoverLine: "rgba(15, 23, 42, 0.45)",
      hoverDot: "#0f172a",
      orbitRing: "rgba(15, 23, 42, 0.14)",
      triad: "rgba(15, 23, 42, 0.28)",
      initBack: "rgba(217, 119, 6, 0.38)",
      initFront: "rgba(217, 119, 6, 0.88)",
      truthBack: "rgba(5, 150, 105, 0.48)",
      estBack: "rgba(2, 132, 199, 0.52)",
      earthStops: ["#e0f2fe", "#93c5fd", "#3b82f6"],
      earthLimb: "rgba(2, 132, 199, 0.78)",
      earthGrid: "rgba(30, 58, 138, 0.26)",
      sunStops: ["#fef08a", "#f59e0b", "#b45309"],
      sunLimb: "rgba(180, 83, 9, 0.75)",
      losLine: "rgba(15, 23, 42, 0.82)",
      scStroke: "#ffffff",
      handleFill: "#ffffff",
      handleStroke: "#0f172a",
      handleInk: "#0f172a",
      skyFill: "#ffffff",
      skyGrid: "rgba(15, 23, 42, 0.15)",
      skyArc: "rgba(2, 132, 199, 0.42)",
      skyInactiveDot: "#64748b",
      skyInactiveText: "#475569",
    },
  };

  let COL = document.documentElement.getAttribute("data-theme") === "light" ? PALETTES.light : PALETTES.dark;

  const state = {
    presets: [],
    activePresetId: null,
    catalog: [],
    ephemDetected: null,
    selectedScenario: "mars",
    flightReport: null,
    simReport: null,
    gdopData: null,
    wfMode: "wipe",
    wfWipe: 0.5,
    obsMode: "roemer",
    simScale: "log",
    camFlight: { yaw: 0.72, pitch: 0.44, zoom: 1.0, playing: true, phase: 0 },
    camSim: { yaw: 0.78, pitch: 0.36, zoom: 1.18, playing: true, phase: 0 },
    tabStatus: {
      flight: { mode: "ok", text: "NOMINAL · STANDBY" },
      deepspace: { mode: "ok", text: "DEEP-SPACE READY" },
      gdop: { mode: "ok", text: "CONSTELLATION LAB" },
    },
    activeTab: "flight",
    hoverFlightObs: null,
    hoverFlightResid: null,
    hoverFlightProf: null,
    hoverSimConv: null,
    stars: [],
  };

  // Deterministic subtle starfield for 3D space viewport
  {
    let seed = 4219;
    for (let i = 0; i < 95; i++) {
      seed = (seed * 1664525 + 1013904223) >>> 0;
      const x = (seed & 0xffff) / 65536;
      seed = (seed * 1664525 + 1013904223) >>> 0;
      const y = (seed & 0xffff) / 65536;
      seed = (seed * 1664525 + 1013904223) >>> 0;
      const a = 0.12 + ((seed & 0xff) / 255) * 0.38;
      state.stars.push([x, y, a, (seed & 7) === 0 ? 1.4 : 0.9]);
    }
  }

  // ---- HiDPI Canvas Prep ----
  function prepCanvas(cv) {
    if (!cv) return null;
    const rect = cv.getBoundingClientRect();
    if (rect.width < 10 || rect.height < 10) return null;
    const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    const w = Math.round(rect.width * dpr);
    const h = Math.round(rect.height * dpr);
    if (cv.width !== w || cv.height !== h) {
      cv.width = w;
      cv.height = h;
    }
    const ctx = cv.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, W: rect.width, H: rect.height };
  }

  function setStatus(mode, text, tabKey) {
    const key = tabKey || state.activeTab;
    state.tabStatus[key] = { mode, text };
    if (key !== state.activeTab) return;
    const pill = $("statusPill");
    pill.classList.remove("busy", "fault");
    if (mode === "busy") pill.classList.add("busy");
    if (mode === "fault") pill.classList.add("fault");
    $("statusText").textContent = text;
  }

  function restoreTabStatus(tabKey) {
    const st = state.tabStatus[tabKey] || { mode: "ok", text: "NOMINAL" };
    const pill = $("statusPill");
    pill.classList.remove("busy", "fault");
    if (st.mode === "busy") pill.classList.add("busy");
    if (st.mode === "fault") pill.classList.add("fault");
    $("statusText").textContent = st.text;
  }

  // ---- Perceptually-Uniform Inferno LUT (scientific heatmaps) ----
  const INFERNO = [
    [6, 8, 18], [26, 12, 56], [66, 10, 104], [106, 23, 110],
    [147, 38, 103], [188, 55, 84], [221, 81, 58], [243, 119, 25],
    [252, 165, 10], [246, 215, 70], [252, 255, 164],
  ];
  function infernoRGB(t) {
    const x = Math.max(0, Math.min(1, t)) * (INFERNO.length - 1);
    const i = Math.min(INFERNO.length - 2, Math.floor(x));
    const f = x - i;
    const a = INFERNO[i], b = INFERNO[i + 1];
    const r = Math.round(a[0] + (b[0] - a[0]) * f);
    const g = Math.round(a[1] + (b[1] - a[1]) * f);
    const bl = Math.round(a[2] + (b[2] - a[2]) * f);
    return `rgb(${r},${g},${bl})`;
  }

  // ---- Quantitative Rayleigh Coherence R & Circular Phase Spread ----
  function waterfallCoherence(wf) {
    if (!wf || !wf.rows || !wf.rows.length) return { stdCyc: 0, R: 0 };
    const nb = wf.n_bins;
    let c = 0, s = 0;
    for (const row of wf.rows) {
      let best = 0, bv = -1;
      for (let i = 0; i < nb; i++) if (row[i] > bv) { bv = row[i]; best = i; }
      const ang = ((best + 0.5) / nb) * Math.PI * 2;
      c += Math.cos(ang);
      s += Math.sin(ang);
    }
    const R = Math.hypot(c, s) / wf.rows.length;
    const stdCyc = Math.sqrt(Math.max(0, -2 * Math.log(Math.max(R, 1e-9)))) / (2 * Math.PI);
    return { stdCyc, R };
  }

  // ---- Nice Axis Tick Generator ----
  function niceTicks(minV, maxV, count = 5) {
    if (!Number.isFinite(minV) || !Number.isFinite(maxV) || maxV <= minV) return [0];
    const rawStep = (maxV - minV) / Math.max(1, count);
    const pow = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const frac = rawStep / pow;
    const niceFrac = frac <= 1.2 ? 1 : frac <= 2.5 ? 2 : frac <= 6 ? 5 : 10;
    const step = niceFrac * pow;
    const start = Math.ceil(minV / step) * step;
    const ticks = [];
    for (let v = start; v <= maxV + step * 1e-6; v += step) {
      ticks.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    }
    return ticks;
  }

  function fmtTick(v) {
    const a = Math.abs(v);
    if (a === 0) return "0";
    if (a >= 1000) return Math.round(v).toString();
    if (a >= 10) return v.toFixed(1).replace(/\.0$/, "");
    if (a >= 0.1) return v.toFixed(2).replace(/0$/, "").replace(/\.$/, "");
    return v.toExponential(1);
  }

  // ============================================================================
  // 1. INTERACTIVE 3D SPACECRAFT ORBIT VIEWPORT (HiDPI + Globe + Camera Presets)
  // ============================================================================
  function drawOrbit3D(canvasId, sol, cam, pulsarVec, isHelio) {
    const p = prepCanvas($(canvasId));
    if (!p) return;
    const { ctx, W, H } = p;
    ctx.fillStyle = COL.bg;
    ctx.fillRect(0, 0, W, H);

    // Background ambiance: deep-space starfield in dark mode, precision CAD crosshair reticle in light mode
    if (COL.isLight) {
      const bgGrad = ctx.createRadialGradient(W * 0.5, H * 0.5, 20, W * 0.5, H * 0.5, Math.max(W, H) * 0.68);
      bgGrad.addColorStop(0, "#ffffff");
      bgGrad.addColorStop(1, "#eef3f9");
      ctx.fillStyle = bgGrad;
      ctx.fillRect(0, 0, W, H);
      ctx.strokeStyle = "rgba(15, 23, 42, 0.045)";
      ctx.lineWidth = 1;
      for (let gx = 40; gx < W; gx += 40) {
        ctx.beginPath(); ctx.moveTo(gx, 0); ctx.lineTo(gx, H); ctx.stroke();
      }
      for (let gy = 40; gy < H; gy += 40) {
        ctx.beginPath(); ctx.moveTo(0, gy); ctx.lineTo(W, gy); ctx.stroke();
      }
    } else {
      for (const [sx, sy, sa, sr] of state.stars) {
        ctx.fillStyle = `rgba(226,232,240,${sa.toFixed(2)})`;
        ctx.fillRect(sx * W, sy * H, sr, sr);
      }
    }

    if (!sol || !sol.orbit_track_est_km || !sol.orbit_track_est_km.length) {
      ctx.fillStyle = COL.ink3;
      ctx.font = "11px monospace";
      ctx.fillText("AWAITING TELEMETRY SOLUTION...", W / 2 - 96, H / 2);
      return;
    }

    const est = sol.orbit_track_est_km;
    const tru = sol.orbit_track_truth_km || [];
    const ini = sol.orbit_track_init_km || [];
    let maxR = 1;
    for (const arr of [est, tru, ini]) {
      for (const pt of arr) {
        const m = Math.hypot(pt[0], pt[1], pt[2]);
        if (m > maxR) maxR = m;
      }
    }
    const baseScale = (Math.min(W, H) * 0.37 * cam.zoom) / maxR;
    const cx = W * 0.5, cy = H * 0.5;
    const cyaw = Math.cos(cam.yaw), syaw = Math.sin(cam.yaw);
    const cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch);

    function proj(pt) {
      const x1 = pt[0] * cyaw - pt[1] * syaw;
      const y1 = pt[0] * syaw + pt[1] * cyaw;
      const z1 = pt[2];
      const depth = y1 * cp - z1 * sp;
      const z2 = y1 * sp + z1 * cp;
      return [cx + x1 * baseScale, cy - z2 * baseScale, depth];
    }

    // Subtle inertial XY equatorial reference grid ring
    ctx.strokeStyle = COL.orbitRing;
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let i = 0; i <= 96; i++) {
      const a = (i / 96) * Math.PI * 2;
      const q = proj([maxR * 1.04 * Math.cos(a), maxR * 1.04 * Math.sin(a), 0]);
      i === 0 ? ctx.moveTo(q[0], q[1]) : ctx.lineTo(q[0], q[1]);
    }
    ctx.stroke();

    // Subtle inertial XYZ triad axes near origin
    const axLen = maxR * 0.32;
    const orig = proj([0, 0, 0]);
    for (const [vec, lbl] of [[[axLen, 0, 0], "X"], [[0, axLen, 0], "Y"], [[0, 0, axLen], "Z"]]) {
      const tip = proj(vec);
      ctx.strokeStyle = COL.triad;
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(orig[0], orig[1]); ctx.lineTo(tip[0], tip[1]); ctx.stroke();
      ctx.fillStyle = COL.ink3; ctx.font = "9.5px monospace";
      ctx.fillText(lbl, tip[0] + 3, tip[1] + 3);
    }

    // Helper: draw back or front half of an orbital track for clean 3D occlusion around Earth
    function drawTrackHalf(pts, color, width, dash, frontOnly) {
      if (!pts || pts.length < 2) return;
      ctx.strokeStyle = color;
      ctx.lineWidth = width;
      ctx.setLineDash(dash || []);
      let open = false;
      ctx.beginPath();
      for (let i = 0; i < pts.length; i++) {
        const q = proj(pts[i]);
        const isFront = q[2] >= 0;
        if (isFront === frontOnly) {
          if (!open) { ctx.moveTo(q[0], q[1]); open = true; }
          else ctx.lineTo(q[0], q[1]);
        } else {
          open = false;
        }
      }
      ctx.stroke();
      ctx.setLineDash([]);
    }

    // Draw BACK halves of tracks behind the central body
    drawTrackHalf(ini, COL.initBack, 1.3, [4, 4], false);
    drawTrackHalf(tru, COL.truthBack, 2.0, [], false);
    drawTrackHalf(est, COL.estBack, 2.0, [], false);

    // Central Body: Depth-shaded 3D Wireframe Earth or Sun
    const bodyR = isHelio ? 12 : Math.max(18, Math.min(Math.min(W, H) * 0.30, 6378.137 * baseScale));
    const grad = ctx.createRadialGradient(cx - bodyR * 0.35, cy - bodyR * 0.35, bodyR * 0.08, cx, cy, bodyR);
    if (isHelio) {
      grad.addColorStop(0, COL.sunStops[0]);
      grad.addColorStop(0.5, COL.sunStops[1]);
      grad.addColorStop(1, COL.sunStops[2]);
    } else {
      grad.addColorStop(0, COL.earthStops[0]);
      grad.addColorStop(0.62, COL.earthStops[1]);
      grad.addColorStop(1, COL.earthStops[2]);
    }
    ctx.fillStyle = grad;
    ctx.beginPath(); ctx.arc(cx, cy, bodyR, 0, Math.PI * 2); ctx.fill();
    ctx.strokeStyle = isHelio ? COL.sunLimb : COL.earthLimb;
    ctx.lineWidth = 1.15;
    ctx.stroke();

    // 3D Lat/Lon Wireframe Graticule on Earth (front hemisphere only)
    if (!isHelio && bodyR > 22) {
      const reKm = 6378.137;
      ctx.strokeStyle = COL.earthGrid;
      ctx.lineWidth = 0.85;
      for (let lat = -60; lat <= 60; lat += 30) {
        const lr = lat * Math.PI / 180;
        const z = reKm * Math.sin(lr);
        const rr = reKm * Math.cos(lr);
        let pen = false;
        ctx.beginPath();
        for (let lon = 0; lon <= 360; lon += 10) {
          const a = lon * Math.PI / 180;
          const q = proj([rr * Math.cos(a), rr * Math.sin(a), z]);
          if (q[2] >= 0) { pen ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1]); pen = true; }
          else pen = false;
        }
        ctx.stroke();
      }
      for (let lon = 0; lon < 180; lon += 30) {
        const a = lon * Math.PI / 180;
        let pen = false;
        ctx.beginPath();
        for (let t = 0; t <= 360; t += 10) {
          const tr = t * Math.PI / 180;
          const q = proj([reKm * Math.cos(tr) * Math.cos(a), reKm * Math.cos(tr) * Math.sin(a), reKm * Math.sin(tr)]);
          if (q[2] >= 0) { pen ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1]); pen = true; }
          else pen = false;
        }
        ctx.stroke();
      }
    }

    // Draw FRONT halves of tracks in crisp focus
    drawTrackHalf(ini, COL.initFront, 1.5, [4, 4], true);
    drawTrackHalf(tru, COL.emerald, 2.3, [], true);
    drawTrackHalf(est, COL.cyan, 2.2, [], true);

    // Pulsar Line-of-Sight Unit Vector n̂
    if (pulsarVec) {
      const tip = proj([pulsarVec[0] * maxR * 1.16, pulsarVec[1] * maxR * 1.16, pulsarVec[2] * maxR * 1.16]);
      ctx.strokeStyle = COL.losLine;
      ctx.lineWidth = 1.4;
      ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(orig[0], orig[1]); ctx.lineTo(tip[0], tip[1]); ctx.stroke();
      ctx.setLineDash([]);
      // Arrowhead
      const ang = Math.atan2(tip[1] - orig[1], tip[0] - orig[0]);
      ctx.fillStyle = COL.ink;
      ctx.beginPath();
      ctx.moveTo(tip[0], tip[1]);
      ctx.lineTo(tip[0] - 8 * Math.cos(ang - 0.35), tip[1] - 8 * Math.sin(ang - 0.35));
      ctx.lineTo(tip[0] - 8 * Math.cos(ang + 0.35), tip[1] - 8 * Math.sin(ang + 0.35));
      ctx.closePath(); ctx.fill();
      ctx.font = "600 10.5px monospace";
      ctx.fillText("n̂ PULSAR", tip[0] + 6, tip[1] + 3);
    }

    // Animated Live Spacecraft Marker along XNAV Trajectory
    const idx = Math.floor(cam.phase * (est.length - 1)) % est.length;
    const scPt = proj(est[idx]);
    // Outer radar ring
    ctx.strokeStyle = COL.cyanRing;
    ctx.lineWidth = 1.3;
    ctx.beginPath(); ctx.arc(scPt[0], scPt[1], 8, 0, Math.PI * 2); ctx.stroke();
    ctx.fillStyle = COL.cyan;
    ctx.beginPath(); ctx.arc(scPt[0], scPt[1], 3.8, 0, Math.PI * 2); ctx.fill();
    ctx.strokeStyle = COL.scStroke; ctx.lineWidth = 1.25; ctx.stroke();

    if (tru.length === est.length) {
      const trPt = proj(tru[idx]);
      ctx.fillStyle = COL.emerald;
      ctx.beginPath(); ctx.arc(trPt[0], trPt[1], 3.0, 0, Math.PI * 2); ctx.fill();
    }
  }

  // ============================================================================
  // 2. INTERACTIVE 2D PHASE-TIME WATERFALL (WIPE CURTAIN + SPLIT MODE + COLORBAR)
  // ============================================================================
  function drawWaterfallMaster() {
    const cv = $("wfCanvas");
    const p = prepCanvas(cv);
    if (!p) return;
    const { ctx, W, H } = p;
    ctx.fillStyle = COL.bg;
    ctx.fillRect(0, 0, W, H);

    const rep = state.flightReport;
    if (!rep || !rep.waterfall_before || !rep.waterfall_after) {
      ctx.fillStyle = COL.ink3; ctx.font = "11px monospace";
      ctx.fillText("AWAITING PHOTON WATERFALL...", W / 2 - 90, H / 2);
      return;
    }
    const wfB = rep.waterfall_before;
    const wfA = rep.waterfall_after;

    const padL = 44, padR = 46, padT = 32, padB = 34;
    const pw = W - padL - padR;
    const ph = H - padT - padB;

    function blitHeatmap(wf, x0, y0, w, h, clipX0, clipX1) {
      ctx.save();
      ctx.beginPath();
      ctx.rect(clipX0, y0, Math.max(0, clipX1 - clipX0), h);
      ctx.clip();
      const nrows = wf.rows.length;
      const nbins = wf.n_bins;
      const cw = w / nbins;
      const ch = h / nrows;
      for (let r = 0; r < nrows; r++) {
        const y = y0 + (nrows - 1 - r) * ch;
        const row = wf.rows[r];
        for (let c = 0; c < nbins; c++) {
          ctx.fillStyle = infernoRGB(row[c]);
          ctx.fillRect(x0 + c * cw, y, cw + 0.7, ch + 0.7);
        }
      }
      ctx.restore();
    }

    if (state.wfMode === "wipe") {
      $("wfWipeWrap").classList.remove("hidden");
      cv.classList.add("wipeable");
      const splitX = padL + pw * state.wfWipe;
      blitHeatmap(wfB, padL, padT, pw, ph, padL, splitX);
      blitHeatmap(wfA, padL, padT, pw, ph, splitX, padL + pw);

      // Crisp double-contrast hairline wipe curtain + handle
      ctx.strokeStyle = "rgba(0, 0, 0, 0.5)";
      ctx.lineWidth = 3.2;
      ctx.beginPath(); ctx.moveTo(splitX, padT - 3); ctx.lineTo(splitX, padT + ph + 3); ctx.stroke();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.moveTo(splitX, padT - 3); ctx.lineTo(splitX, padT + ph + 3); ctx.stroke();
      ctx.fillStyle = COL.handleFill;
      ctx.strokeStyle = COL.handleStroke;
      ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.arc(splitX, padT + ph * 0.5, 9, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      ctx.fillStyle = COL.handleInk; ctx.font = "bold 9px monospace";
      ctx.fillText("◂▸", splitX - 5.5, padT + ph * 0.5 + 3);

      // Axes
      ctx.strokeStyle = COL.axis; ctx.lineWidth = 1;
      ctx.strokeRect(padL, padT, pw, ph);
      ctx.fillStyle = COL.ink2; ctx.font = "10px monospace";
      for (let k = 0; k <= 4; k++) {
        const x = padL + (k / 4) * pw;
        ctx.fillText((k * 0.25).toFixed(2), x - 11, padT + ph + 13);
      }
      ctx.fillStyle = COL.ink3;
      ctx.fillText("PHASE (cycles)", padL + pw / 2 - 42, H - 5);
    } else {
      $("wfWipeWrap").classList.add("hidden");
      cv.classList.remove("wipeable");
      const gap = 12;
      const halfW = (pw - gap) / 2;
      blitHeatmap(wfB, padL, padT, halfW, ph, padL, padL + halfW);
      blitHeatmap(wfA, padL + halfW + gap, padT, halfW, ph, padL + halfW + gap, padL + pw);
      ctx.strokeStyle = COL.axis; ctx.lineWidth = 1;
      ctx.strokeRect(padL, padT, halfW, ph);
      ctx.strokeRect(padL + halfW + gap, padT, halfW, ph);
      ctx.fillStyle = COL.ink2; ctx.font = "10px monospace";
      for (const ox of [padL, padL + halfW + gap]) {
        ctx.fillText("0.0", ox, padT + ph + 13);
        ctx.fillText("0.5", ox + halfW / 2 - 8, padT + ph + 13);
        ctx.fillText("1.0", ox + halfW - 18, padT + ph + 13);
      }
    }

    // Y-axis Elapsed Time labels
    const t0 = wfB.t_centers_s[0], t1 = wfB.t_centers_s[wfB.t_centers_s.length - 1];
    const spanMin = Math.max(1, (t1 - t0) / 60);
    ctx.fillStyle = COL.ink2; ctx.font = "10px monospace";
    ctx.fillText("0m", 10, padT + ph);
    ctx.fillText(`${Math.round(spanMin / 2)}m`, 6, padT + ph / 2 + 3);
    ctx.fillText(`${Math.round(spanMin)}m`, 6, padT + 9);

    // Scientific Colorbar on right margin
    const cbX = padL + pw + 10, cbW = 9;
    for (let i = 0; i < ph; i++) {
      ctx.fillStyle = infernoRGB(1 - i / ph);
      ctx.fillRect(cbX, padT + i, cbW, 1.4);
    }
    ctx.strokeStyle = COL.axis; ctx.strokeRect(cbX, padT, cbW, ph);
    ctx.fillStyle = COL.ink3; ctx.font = "9px monospace";
    ctx.fillText("1.0", cbX + 12, padT + 7);
    ctx.fillText("0.5", cbX + 12, padT + ph / 2 + 3);
    ctx.fillText("0.0", cbX + 12, padT + ph);
  }

  // ============================================================================
  // 3. PRECISION SCIENTIFIC 2D CHART ENGINE (HiDPI + Log/Linear + Hover Crosshair)
  // ============================================================================
  const chartLayouts = new Map();

  function drawSciChart(canvasId, seriesList, opts) {
    const cv = $(canvasId);
    const p = prepCanvas(cv);
    if (!p) return;
    const { ctx, W, H } = p;
    ctx.fillStyle = COL.bg;
    ctx.fillRect(0, 0, W, H);

    const padL = 54, padR = 14, padT = 16, padB = 30;
    const pw = W - padL - padR;
    const ph = H - padT - padB;
    const useLogY = !!opts.logY;

    let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
    for (const s of seriesList) {
      for (const pt of s.pts) {
        if (!Number.isFinite(pt[0]) || !Number.isFinite(pt[1])) continue;
        const yv = useLogY ? Math.max(pt[1], 0.5) : pt[1];
        if (pt[0] < xmin) xmin = pt[0];
        if (pt[0] > xmax) xmax = pt[0];
        if (yv < ymin) ymin = yv;
        if (yv > ymax) ymax = yv;
        if (pt[2] && !useLogY) {
          if (pt[1] - pt[2] < ymin) ymin = pt[1] - pt[2];
          if (pt[1] + pt[2] > ymax) ymax = pt[1] + pt[2];
        }
      }
    }
    if (!Number.isFinite(xmin)) return;
    if (xmax <= xmin) xmax = xmin + 1;

    if (useLogY) {
      ymin = Math.pow(10, Math.floor(Math.log10(Math.max(0.5, ymin))));
      ymax = Math.pow(10, Math.ceil(Math.log10(Math.max(10, ymax * 1.25))));
    } else if (opts.ySymmetric) {
      const m = Math.max(Math.abs(ymin), Math.abs(ymax), 1e-6) * 1.15;
      ymin = -m; ymax = m;
    } else {
      const dy = Math.max(1e-6, ymax - ymin);
      ymin = opts.yMinZero ? 0 : ymin - dy * 0.08;
      ymax += dy * 0.12;
    }

    const sx = (x) => padL + ((x - xmin) / (xmax - xmin)) * pw;
    const sy = (y) => {
      if (useLogY) {
        const lv = Math.log10(Math.max(ymin, y));
        const l0 = Math.log10(ymin), l1 = Math.log10(ymax);
        return padT + ph - ((lv - l0) / (l1 - l0)) * ph;
      }
      return padT + ph - ((y - ymin) / (ymax - ymin)) * ph;
    };

    chartLayouts.set(canvasId, { padL, padR, padT, padB, pw, ph, xmin, xmax, ymin, ymax, sx, sy });

    // Y gridlines & nice ticks
    ctx.font = "10px monospace";
    const yTicks = useLogY
      ? (() => { const arr = []; for (let e = Math.round(Math.log10(ymin)); e <= Math.round(Math.log10(ymax)); e++) arr.push(Math.pow(10, e)); return arr; })()
      : niceTicks(ymin, ymax, 4);

    for (const tv of yTicks) {
      const y = sy(tv);
      if (y < padT - 2 || y > padT + ph + 2) continue;
      ctx.strokeStyle = tv === 0 && !useLogY ? COL.zeroLine : COL.grid;
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(padL + pw, y); ctx.stroke();
      ctx.fillStyle = COL.ink3;
      ctx.textAlign = "right";
      ctx.fillText(fmtTick(tv), padL - 7, y + 3.5);
    }

    // X gridlines & nice ticks
    const xTicks = niceTicks(xmin, xmax, 5);
    ctx.textAlign = "center";
    for (const tv of xTicks) {
      const x = sx(tv);
      if (x < padL - 2 || x > padL + pw + 2) continue;
      ctx.strokeStyle = COL.grid;
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, padT + ph); ctx.stroke();
      ctx.fillStyle = COL.ink3;
      ctx.fillText(fmtTick(tv), x, padT + ph + 14);
    }
    ctx.textAlign = "left";

    // Axis frame
    ctx.strokeStyle = COL.axis; ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, pw, ph);

    // Axis unit titles
    if (opts.yUnit) {
      ctx.fillStyle = COL.ink2; ctx.font = "10px monospace";
      ctx.fillText(opts.yUnit, padL + 6, padT + 11);
    }
    if (opts.xUnit) {
      ctx.fillStyle = COL.ink3; ctx.font = "10px monospace";
      ctx.textAlign = "right";
      ctx.fillText(opts.xUnit, padL + pw, H - 3);
      ctx.textAlign = "left";
    }

    // Clip plot body
    ctx.save();
    ctx.beginPath(); ctx.rect(padL, padT, pw, ph); ctx.clip();

    // Optional shaded occultation / gap regions
    if (opts.gaps && opts.gaps.length) {
      for (const [ga, gb] of opts.gaps) {
        const x0 = sx(ga), x1 = sx(gb);
        ctx.fillStyle = COL.gapFill;
        ctx.fillRect(x0, padT, Math.max(0, x1 - x0), ph);
        if (x1 - x0 > 58) {
          ctx.fillStyle = COL.gapText;
          ctx.font = "9px monospace";
          ctx.textAlign = "center";
          ctx.fillText("EARTH OCCULT.", 0.5 * (x0 + x1), padT + ph - 8);
          ctx.textAlign = "left";
        }
      }
    }

    for (const s of seriesList) {
      if (!s.pts.length) continue;
      if (s.kind === "area") {
        ctx.fillStyle = s.color;
        ctx.beginPath();
        s.pts.forEach((pt, idx) => { const x = sx(pt[0]), y = sy(pt[1]); idx === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); });
        ctx.lineTo(sx(s.pts[s.pts.length - 1][0]), padT + ph);
        ctx.lineTo(sx(s.pts[0][0]), padT + ph);
        ctx.closePath(); ctx.fill();
      } else if (s.kind === "line") {
        ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.8; ctx.setLineDash(s.dash || []);
        ctx.beginPath();
        let prevX = null;
        for (let idx = 0; idx < s.pts.length; idx++) {
          const pt = s.pts[idx];
          const x = sx(pt[0]), y = sy(pt[1]);
          const breakGap = s.maxGapX && prevX != null && (pt[0] - prevX) > s.maxGapX;
          if (idx === 0 || breakGap) ctx.moveTo(x, y);
          else ctx.lineTo(x, y);
          prevX = pt[0];
        }
        ctx.stroke(); ctx.setLineDash([]);
      } else if (s.kind === "scatter") {
        for (const pt of s.pts) {
          const x = sx(pt[0]), y = sy(pt[1]);
          if (pt[2] && !useLogY) {
            ctx.strokeStyle = s.errColor || s.color;
            ctx.lineWidth = 1;
            ctx.beginPath(); ctx.moveTo(x, sy(pt[1] + pt[2])); ctx.lineTo(x, sy(pt[1] - pt[2])); ctx.stroke();
          }
          ctx.fillStyle = s.color;
          ctx.beginPath();
          if (s.diamond) {
            ctx.moveTo(x, y - 5.5); ctx.lineTo(x + 5.5, y); ctx.lineTo(x, y + 5.5); ctx.lineTo(x - 5.5, y); ctx.closePath();
          } else {
            ctx.arc(x, y, s.radius || 2.8, 0, Math.PI * 2);
          }
          ctx.fill();
        }
      }
    }

    // Hover vertical crosshair
    if (opts.hoverX != null) {
      const hx = sx(opts.hoverX);
      ctx.strokeStyle = COL.hoverLine;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(hx, padT); ctx.lineTo(hx, padT + ph); ctx.stroke();
      ctx.setLineDash([]);
      if (opts.hoverY != null) {
        const hy = sy(opts.hoverY);
        ctx.fillStyle = COL.hoverDot;
        ctx.beginPath(); ctx.arc(hx, hy, 4, 0, Math.PI * 2); ctx.fill();
      }
    }
    ctx.restore();
  }

  // ---- SWaP Horizontal Bar Chart (CubeSat -> LAXPC) ----
  function drawSwapChart(canvasId, swapCurve) {
    const p = prepCanvas($(canvasId));
    if (!p) return;
    const { ctx, W, H } = p;
    ctx.fillStyle = COL.bg; ctx.fillRect(0, 0, W, H);
    if (!swapCurve || !swapCurve.length) return;

    const padL = 185, padR = 72, padT = 14, padB = 22;
    const pw = W - padL - padR, ph = H - padT - padB;
    const maxV = Math.max(...swapCurve.map((d) => d.crlb_3d_unknown_clock_km), 10) * 1.12;
    const rowH = ph / swapCurve.length;

    ctx.font = "11px monospace";
    swapCurve.forEach((d, idx) => {
      const y = padT + idx * rowH;
      const barH = Math.max(7, rowH * 0.28);
      const w4 = (d.crlb_3d_unknown_clock_km / maxV) * pw;
      const w3 = (d.crlb_3d_known_clock_km / maxV) * pw;

      ctx.fillStyle = COL.ink2; ctx.textAlign = "right";
      ctx.fillText(d.label, padL - 12, y + rowH * 0.54);

      ctx.fillStyle = COL.cyanTrack;
      ctx.fillRect(padL, y + rowH * 0.16, pw, barH);
      ctx.fillStyle = COL.cyan;
      ctx.fillRect(padL, y + rowH * 0.16, w4, barH);

      ctx.fillStyle = COL.emerald;
      ctx.fillRect(padL, y + rowH * 0.16 + barH + 3, w3, barH * 0.85);

      ctx.textAlign = "left";
      ctx.fillStyle = COL.ink;
      ctx.fillText(`${d.crlb_3d_unknown_clock_km.toFixed(1)} km`, padL + w4 + 7, y + rowH * 0.16 + barH - 1);
      ctx.fillStyle = COL.emerald;
      ctx.fillText(`${d.crlb_3d_known_clock_km.toFixed(1)}`, padL + w3 + 7, y + rowH * 0.16 + barH * 1.85 + 2);
    });
  }

  // ---- True Mollweide Equal-Area All-Sky Projection (Newton-Raphson theta) ----
  function drawMollweideSky(canvasId, allPulsars, selectedNames) {
    const p = prepCanvas($(canvasId));
    if (!p) return;
    const { ctx, W, H } = p;
    ctx.fillStyle = COL.bg; ctx.fillRect(0, 0, W, H);

    const cx = W * 0.5, cy = H * 0.5;
    const rx = Math.min(W * 0.45, H * 0.86);
    const ry = rx * 0.5;

    function moll(raDeg, decDeg) {
      // Center map at RA = 180° (astro convention: RA increases right-to-left or left-to-right; left-to-right intuitive for GNC)
      const lon = ((raDeg - 180) * Math.PI) / 180;
      const lat = (decDeg * Math.PI) / 180;
      let th = lat;
      for (let k = 0; k < 8; k++) {
        const f = 2 * th + Math.sin(2 * th) - Math.PI * Math.sin(lat);
        const fp = 2 + 2 * Math.cos(2 * th);
        if (Math.abs(fp) < 1e-9) break;
        th -= f / fp;
      }
      const x = cx + (rx / Math.PI) * lon * Math.cos(th);
      const y = cy - ry * Math.sin(th);
      return [x, y];
    }

    // Outer ellipse fill & rim
    ctx.fillStyle = COL.skyFill;
    ctx.beginPath(); ctx.ellipse(cx, cy, rx, ry, 0, 0, Math.PI * 2); ctx.fill();
    ctx.strokeStyle = COL.axis; ctx.lineWidth = 1.2; ctx.stroke();

    // Parallels & Meridians
    ctx.strokeStyle = COL.skyGrid; ctx.lineWidth = 0.9;
    for (let dec = -60; dec <= 60; dec += 30) {
      ctx.beginPath();
      for (let ra = 0; ra <= 360; ra += 6) {
        const q = moll(ra, dec);
        ra === 0 ? ctx.moveTo(q[0], q[1]) : ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke();
      const lbl = moll(0, dec);
      ctx.fillStyle = COL.ink2; ctx.font = "10px monospace"; ctx.textAlign = "right";
      ctx.fillText(`${dec >= 0 ? "+" : ""}${dec}°`, lbl[0] - 6, lbl[1] + 3);
    }
    for (let ra = 30; ra < 360; ra += 30) {
      ctx.beginPath();
      for (let dec = -88; dec <= 88; dec += 4) {
        const q = moll(ra, dec);
        dec === -88 ? ctx.moveTo(q[0], q[1]) : ctx.lineTo(q[0], q[1]);
      }
      ctx.stroke();
      if (ra % 60 === 0) {
        const q = moll(ra, 0);
        ctx.fillStyle = COL.ink2; ctx.font = "10px monospace"; ctx.textAlign = "center";
        ctx.fillText(`${ra}°`, q[0], q[1] + 13);
      }
    }
    ctx.textAlign = "left";

    // Baseline tetrahedron arcs connecting selected constellation
    const sel = allPulsars.filter((ps) => selectedNames.has(ps.name));
    ctx.strokeStyle = COL.skyArc;
    ctx.lineWidth = 1.25;
    ctx.setLineDash([4, 3]);
    for (let i = 0; i < sel.length; i++) {
      for (let j = i + 1; j < sel.length; j++) {
        const a = moll(sel[i].ra_deg, sel[i].dec_deg);
        const b = moll(sel[j].ra_deg, sel[j].dec_deg);
        ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke();
      }
    }
    ctx.setLineDash([]);

    // Pulsar beacons (deduplicate overlapping sky positions like Crab 2016/2018)
    const seenSky = new Map();
    const sortedPulsars = [...allPulsars].sort((a, b) => Number(selectedNames.has(b.name)) - Number(selectedNames.has(a.name)));
    for (const ps of sortedPulsars) {
      const key = `${ps.ra_deg.toFixed(1)},${ps.dec_deg.toFixed(1)}`;
      if (seenSky.has(key)) continue;
      seenSky.set(key, true);
      const [x, y] = moll(ps.ra_deg, ps.dec_deg);
      const on = selectedNames.has(ps.name);
      if (on) {
        ctx.strokeStyle = COL.cyanRing;
        ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.arc(x, y, 10, 0, Math.PI * 2); ctx.stroke();
      }
      ctx.fillStyle = on ? COL.cyan : COL.skyInactiveDot;
      ctx.beginPath(); ctx.arc(x, y, on ? 5.0 : 3.4, 0, Math.PI * 2); ctx.fill();
      ctx.fillStyle = on ? COL.ink : COL.skyInactiveText;
      ctx.font = on ? "700 10.5px monospace" : "10px monospace";
      const labelOffX = x > cx + rx * 0.55 ? -95 : 10;
      ctx.fillText(ps.name, x + labelOffX, y + 3.5);
    }
  }

  // ============================================================================
  // RENDERERS & CROSSHAIR HOVER LOGIC
  // ============================================================================
  function renderFlightCharts() {
    const rep = state.flightReport;
    if (!rep) return;
    const s = rep.solution;
    const ep = s.epochs;

    const ra = rep.pulsar.ra_deg * Math.PI / 180;
    const dec = rep.pulsar.dec_deg * Math.PI / 180;
    drawOrbit3D("orbit3dFlight", s, state.camFlight, [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)], false);
    drawWaterfallMaster();

    // Roemer vs Doppler toggle chart (with smooth continuous orbital sinusoid & shaded Earth-occultation gaps!)
    const isDop = state.obsMode === "doppler";
    $("obsChartTitle").textContent = isDop
      ? "Orbital Doppler Velocity (km/s)"
      : "Spacecraft Roemer Delay (ms)";

    // Detect Earth-occultation / SAA gaps (> 8 min between consecutive slices)
    const gaps = [];
    for (let i = 1; i < ep.length; i++) {
      if (ep[i].t_rel_min - ep[i - 1].t_rel_min > 8.0) {
        gaps.push([ep[i - 1].t_rel_min, ep[i].t_rel_min]);
      }
    }

    // Build smooth continuous 180-point orbital Roemer wave directly from dense 3D tracks!
    const pVec = [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)];
    const tSpanMin = ep.length ? ep[ep.length - 1].t_rel_min : 1;
    const C_KM_MS = 299.792458; // km per ms
    const denseTruthRoemer = (!isDop && s.orbit_track_truth_km && s.orbit_track_truth_km.length > 2)
      ? s.orbit_track_truth_km.map((pt, i, arr) => [
          (i / (arr.length - 1)) * tSpanMin,
          (pt[0] * pVec[0] + pt[1] * pVec[1] + pt[2] * pVec[2]) / C_KM_MS,
        ])
      : ep.filter((e) => (isDop ? e.truth_doppler_kms != null : e.truth_roemer_ms != null))
          .map((e) => [e.t_rel_min, isDop ? e.truth_doppler_kms : e.truth_roemer_ms]);

    const densePredRoemer = (!isDop && s.orbit_track_est_km && s.orbit_track_est_km.length > 2)
      ? s.orbit_track_est_km.map((pt, i, arr) => [
          (i / (arr.length - 1)) * tSpanMin,
          (pt[0] * pVec[0] + pt[1] * pVec[1] + pt[2] * pVec[2]) / C_KM_MS,
        ])
      : ep.map((e) => [e.t_rel_min, isDop ? e.pred_doppler_kms : e.pred_roemer_ms]);

    const measPts = ep.map((e) => [
      e.t_rel_min,
      isDop ? e.meas_doppler_kms : e.meas_roemer_ms,
      isDop ? 0 : e.toa_sigma_us * 1e-3,
    ]);
    drawSciChart("roemerFlight", [
      { kind: "line", pts: denseTruthRoemer, color: COL.emerald, width: 2.0, maxGapX: isDop ? 8.0 : 0 },
      { kind: "line", pts: densePredRoemer, color: COL.cyan, width: 1.5, dash: [4, 3], maxGapX: isDop ? 8.0 : 0 },
      { kind: "scatter", pts: measPts, color: COL.amber, radius: 2.9 },
    ], {
      yUnit: isDop ? "v_LOS (km/s)" : "Δt_Roemer (ms)",
      xUnit: "ELAPSED TIME (min)",
      ySymmetric: true,
      gaps,
      hoverX: state.hoverFlightObs?.t_rel_min,
      hoverY: state.hoverFlightObs ? (isDop ? state.hoverFlightObs.meas_doppler_kms : state.hoverFlightObs.meas_roemer_ms) : null,
    });

    // Post-fit Residuals (with shaded occultation bands)
    const resPts = ep.map((e) => [e.t_rel_min, e.post_fit_residual_us, e.toa_sigma_us]);
    drawSciChart("residFlight", [
      { kind: "scatter", pts: resPts, color: COL.cyan, errColor: COL.cyanErr, radius: 2.8 },
    ], {
      yUnit: "RESIDUAL (µs)",
      xUnit: "TIME (min)",
      ySymmetric: true,
      gaps,
      hoverX: state.hoverFlightResid?.t_rel_min,
      hoverY: state.hoverFlightResid?.post_fit_residual_us,
    });

    // Folded Pulsar Profile
    const profPts = rep.template_phase.map((ph, i) => [ph, rep.template_counts[i]]);
    drawSciChart("profileFlight", [
      { kind: "area", pts: profPts, color: COL.cyanArea },
      { kind: "line", pts: profPts, color: COL.cyan, width: 1.9 },
    ], {
      yUnit: "COUNTS / BIN",
      xUnit: "PULSE PHASE",
      hoverX: state.hoverFlightProf?.ph,
      hoverY: state.hoverFlightProf?.cnt,
    });
  }

  function renderFlight(rep) {
    state.flightReport = rep;
    const s = rep.solution;
    const cohB = waterfallCoherence(rep.waterfall_before);
    const cohA = waterfallCoherence(rep.waterfall_after);
    const snapRatio = cohA.stdCyc > 1e-6 ? cohB.stdCyc / cohA.stdCyc : 1;

    $("kpiFInit").textContent = s.init_pos_err_km != null ? `${s.init_pos_err_km.toFixed(0)} km` : "BLIND";
    $("kpiFInitSub").textContent = s.init_vel_err_ms != null ? `${s.init_vel_err_ms.toFixed(0)} m/s vel offset` : "no prior .orb";
    $("kpiFRadial").textContent = s.rms_radial_km != null ? `${s.rms_radial_km.toFixed(2)} km` : "—";
    $("kpiFLosSub").textContent = s.rms_los_km != null ? `LOS ${s.rms_los_km.toFixed(1)} · AT ${(s.rms_along_track_km ?? 0).toFixed(1)} km` : "—";
    $("kpiFToa").textContent = `${s.post_fit_toa_rms_us.toFixed(1)} µs`;
    $("kpiFCrlbSub").textContent = `CRLB ${s.median_crlb_us.toFixed(1)} µs (${s.n_measurements} slices)`;
    $("kpiFSnap").textContent = `${snapRatio.toFixed(0)}× LOCK`;
    $("kpiFSnapSub").textContent = `R: ${cohB.R.toFixed(2)} → ${cohA.R.toFixed(4)}`;
    $("kpiF3d").textContent = s.min_3d_km != null ? `${s.min_3d_km.toFixed(1)} km` : "—";
    $("kpiFVelSub").textContent = s.rms_vel_ms != null ? `Vel RMS ${s.rms_vel_ms.toFixed(1)} m/s` : "—";
    $("kpiFTime").textContent = `${(rep.elapsed_ms / 1000).toFixed(2)} s`;
    $("kpiFPhotonsSub").textContent = `${(rep.ingest.n_events / 1e6).toFixed(2)}M ${rep.ingest.instrument} photons`;

    $("orbitHudBL").textContent = `ROEMER S-WAVE ±${s.roemer_amplitude_ms.toFixed(2)} ms · ${rep.pulsar.name} · f₀=${rep.refined_f0_hz.toFixed(6)} Hz`;
    $("wfBadgeBefore").textContent = `BEFORE · σ=${cohB.stdCyc.toFixed(3)} cyc (R=${cohB.R.toFixed(2)})`;
    $("wfBadgeAfter").textContent = `AFTER · σ=${cohA.stdCyc.toFixed(4)} cyc (R=${cohA.R.toFixed(4)})`;
    $("residSub").textContent = `RMS ${s.post_fit_toa_rms_us.toFixed(1)} µs · CRLB ${s.median_crlb_us.toFixed(1)} µs · ${s.n_outliers_rejected} gated`;
    $("profSub").textContent = rep.refined_z2 > 0
      ? `${rep.pulsar.name} · P=${(1000 / rep.refined_f0_hz).toFixed(4)} ms · Z²₈=${rep.refined_z2.toFixed(0)}`
      : `${rep.pulsar.name} · P=${(1000 / rep.refined_f0_hz).toFixed(4)} ms · Synthetic Catalog Template`;

    const k = s.final_keplerian;
    $("flightKepGrid").innerHTML = `
      <div><dt>Semi-Major a</dt><dd>${k.semi_major_axis_km.toFixed(1)} km</dd></div>
      <div><dt>Altitude</dt><dd>${k.altitude_km.toFixed(1)} km</dd></div>
      <div><dt>Inclination i</dt><dd>${k.inclination_deg.toFixed(2)}°</dd></div>
      <div><dt>Orbital Period</dt><dd>${k.period_min.toFixed(2)} min</dd></div>
      <div><dt>Eccentricity e</dt><dd>${k.eccentricity.toFixed(5)}</dd></div>
      <div><dt>Solar Ephem</dt><dd>${rep.ephemeris_backend}</dd></div>
    `;
    renderFlightCharts();
  }

  function renderSimCharts() {
    const rep = state.simReport;
    if (!rep) return;
    const s = rep.solution;
    const ep = s.epochs;

    const err3d = ep.map((e) => [e.t_rel_min / 60, Math.max(e.err_3d_km ?? 0.5, 0.5)]);
    const sig3 = ep.map((e) => [e.t_rel_min / 60, Math.max(Math.min(e.sigma3_pos_3d_km, (s.init_pos_err_km ?? 2500) * 1.6), 0.5)]);
    const outs = ep.filter((e) => e.rejected_outlier).map((e) => [e.t_rel_min / 60, Math.max(e.err_3d_km ?? 0.5, 0.5)]);

    drawSciChart("simConvChart", [
      { kind: "area", pts: sig3, color: COL.ukfArea },
      { kind: "line", pts: sig3, color: COL.ukfLine, width: 1.35, dash: [4, 3] },
      { kind: "line", pts: err3d, color: COL.emerald, width: 2.2 },
      { kind: "scatter", pts: outs, color: COL.crimson, diamond: true },
    ], {
      yUnit: state.simScale === "log" ? "3D ERROR (km, LOG)" : "3D ERROR (km)",
      xUnit: "MISSION TIME (hr)",
      logY: state.simScale === "log",
      yMinZero: state.simScale !== "log",
      hoverX: state.hoverSimConv ? state.hoverSimConv.t_rel_min / 60 : null,
      hoverY: state.hoverSimConv?.err_3d_km,
    });

    drawOrbit3D("orbit3dSim", s, state.camSim, null, s.dynamics === "heliocentric");
    drawSwapChart("swapChartSim", rep.swap_trade_curve);
  }

  function renderSim(rep) {
    state.simReport = rep;
    const s = rep.solution;
    const tFin = s.epochs.length ? s.epochs[s.epochs.length - 1].t_s : 0;
    const trueFinBias = rep.config.true_clock_bias_us + rep.config.true_clock_drift_ppb * 1e-3 * tFin;
    const clkDelta = Math.abs(s.final_clock_bias_us - trueFinBias);

    $("kpiSInit").textContent = `${(s.init_pos_err_km ?? 0).toFixed(0)} km`;
    $("kpiSFinal").textContent = `${(s.final_3d_km ?? 0).toFixed(2)} km`;
    $("kpiSMin").textContent = `${(s.min_3d_km ?? 0).toFixed(2)} km`;
    $("kpiSVel").textContent = `${(s.rms_vel_ms ?? 0).toFixed(2)} m/s`;
    $("kpiSClk").textContent = `${clkDelta.toFixed(1)} µs`;
    $("kpiSGate").textContent = `${s.n_outliers_rejected} / ${rep.config.inject_outliers}`;

    const dsnStr = rep.dsn_one_way_light_time_s >= 60
      ? `${(rep.dsn_one_way_light_time_s / 60).toFixed(1)} min`
      : `${rep.dsn_one_way_light_time_s.toFixed(2)} s`;
    $("simDsn").textContent = dsnStr;
    $("simGdop").textContent = rep.constellation_gdop.gdop_4d ? rep.constellation_gdop.gdop_4d.toFixed(2) : "—";
    $("simClkBias").textContent = `Δ ${clkDelta.toFixed(1)} µs`;
    $("simClkDrift").textContent = `${s.final_clock_drift_ppb.toFixed(2)} ppb`;
    $("simOutliersOut").textContent = `${s.n_outliers_rejected} gated`;
    $("simToa").textContent = `${s.post_fit_toa_rms_us.toFixed(1)} µs`;
    $("simOrbitHud").textContent = `${rep.scenario_name.toUpperCase()} · DSN DELAY ${dsnStr}`;

    renderSimCharts();
  }

  // ---- Interactive Crosshair Listeners ----
  function bindChartHover(canvasId, tipId, getItems, getX, formatHtml, setHover, redraw) {
    const cv = $(canvasId), tip = $(tipId);
    cv.addEventListener("pointermove", (e) => {
      const lay = chartLayouts.get(canvasId);
      const items = getItems();
      if (!lay || !items || !items.length) return;
      const r = cv.getBoundingClientRect();
      const mx = e.clientX - r.left;
      if (mx < lay.padL || mx > lay.padL + lay.pw) {
        tip.classList.add("hidden"); setHover(null); redraw(); return;
      }
      const xVal = lay.xmin + ((mx - lay.padL) / lay.pw) * (lay.xmax - lay.xmin);
      let best = items[0], bestD = Infinity;
      for (const it of items) {
        const d = Math.abs(getX(it) - xVal);
        if (d < bestD) { bestD = d; best = it; }
      }
      setHover(best);
      tip.innerHTML = formatHtml(best);
      tip.classList.remove("hidden");
      redraw();
    });
    cv.addEventListener("pointerleave", () => {
      tip.classList.add("hidden"); setHover(null); redraw();
    });
  }

  // ---- 3D Drag & Wheel Zoom ----
  function bind3DControls(canvasId, cam, redraw) {
    const cv = $(canvasId);
    let dragging = false, lx = 0, ly = 0;
    cv.addEventListener("pointerdown", (e) => {
      dragging = true; lx = e.clientX; ly = e.clientY;
      cv.setPointerCapture(e.pointerId);
    });
    cv.addEventListener("pointerup", () => { dragging = false; });
    cv.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      cam.yaw += (e.clientX - lx) * 0.008;
      cam.pitch = Math.max(-1.45, Math.min(1.45, cam.pitch + (e.clientY - ly) * 0.008));
      lx = e.clientX; ly = e.clientY;
      redraw();
    });
    cv.addEventListener("wheel", (e) => {
      e.preventDefault();
      cam.zoom = Math.max(0.65, Math.min(2.2, cam.zoom * (e.deltaY > 0 ? 0.92 : 1.08)));
      redraw();
    }, { passive: false });
  }

  // ---- Smooth 3D Spacecraft Animation Loop ----
  let lastFrame = performance.now();
  function animLoop(now) {
    const dt = Math.min(0.05, (now - lastFrame) / 1000);
    lastFrame = now;
    if ($("tab-flight").classList.contains("active") && state.flightReport && state.camFlight.playing) {
      state.camFlight.phase = (state.camFlight.phase + dt * 0.08) % 1;
      const ra = state.flightReport.pulsar.ra_deg * Math.PI / 180;
      const dec = state.flightReport.pulsar.dec_deg * Math.PI / 180;
      drawOrbit3D("orbit3dFlight", state.flightReport.solution, state.camFlight, [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)], false);
    }
    if ($("tab-deepspace").classList.contains("active") && state.simReport && state.camSim.playing) {
      state.camSim.phase = (state.camSim.phase + dt * 0.07) % 1;
      drawOrbit3D("orbit3dSim", state.simReport.solution, state.camSim, null, state.simReport.solution.dynamics === "heliocentric");
    }
    requestAnimationFrame(animLoop);
  }
  requestAnimationFrame(animLoop);

  // ---- API Calls ----
  async function runFlight() {
    $("flightError").classList.add("hidden");
    $("btnRunFlight").disabled = true;
    $("btnRunFlightTxt").textContent = "SOLVING PHOTON-ONLY ORBIT...";
    setStatus("busy", "DE405 → STAGE A/B/C UKF", "flight");
    try {
      const emin = $("flightEmin").value !== "" ? Number($("flightEmin").value) : null;
      const emax = $("flightEmax").value !== "" ? Number($("flightEmax").value) : null;
      const preset = state.presets.find((x) => x.id === state.activePresetId);
      const body = {
        event_fits: $("flightEventFits").value.trim(),
        truth_orb: $("flightTruthOrb").value.trim() || null,
        ephem_path: state.ephemDetected,
        pulsar: $("flightPulsar").value,
        emin_kev: emin,
        emax_kev: emax,
        slice_sec: Number($("flightSlice").value),
        min_photons: Number($("flightMinPhotons").value) || (preset ? preset.min_photons : 15000),
        init_pos_err_km: Number($("flightPosErr").value),
        init_vel_err_ms: Number($("flightVelErr").value),
        orbit_aided_refold: $("flightRefold").checked,
        photon_mle: $("flightMle").checked,
        strict_blind_template: $("flightStrictBlind").checked,
      };
      const resp = await fetch("/api/solve", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.error || "solve failed");
      renderFlight(data);
      setStatus("ok", `LOCKED · ${(data.elapsed_ms / 1000).toFixed(2)}s`, "flight");
    } catch (err) {
      $("flightError").textContent = err.message;
      $("flightError").classList.remove("hidden");
      setStatus("fault", "SOLVE FAULT", "flight");
    } finally {
      $("btnRunFlight").disabled = false;
      $("btnRunFlightTxt").textContent = "EXECUTE PHOTON-ONLY FIX";
    }
  }

  async function runSim() {
    $("simError").classList.add("hidden");
    $("btnRunSim").disabled = true;
    setStatus("busy", "RUNNING DEEP-SPACE UKF...", "deepspace");
    try {
      const body = {
        scenario: state.selectedScenario,
        detector_area_cm2: Number($("simArea").value),
        init_pos_err_km: Number($("simPosErr").value),
        dwell_sec: Number($("simDwell").value),
        inject_outliers: Number($("simOutliers").value),
      };
      const resp = await fetch("/api/simulate", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.error || "simulation failed");
      renderSim(data);
      setStatus("ok", `LOCKED · ${(data.solution.final_3d_km ?? 0).toFixed(1)} km`, "deepspace");
    } catch (err) {
      $("simError").textContent = err.message;
      $("simError").classList.remove("hidden");
      setStatus("fault", "SIM FAULT", "deepspace");
    } finally {
      $("btnRunSim").disabled = false;
    }
  }

  async function runGdop() {
    const selected = [...document.querySelectorAll("#pulsarChecklist input:checked")].map((x) => x.value);
    if (!selected.length) return;
    setStatus("busy", "COMPUTING 4D GDOP...", "gdop");
    try {
      const resp = await fetch("/api/gdop", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          obs_sec: Number($("gdopObs").value),
          area_cm2: Number($("gdopArea").value),
          pulsar_names: selected,
        }),
      });
      const data = await resp.json();
      if (!resp.ok) throw new Error(data.error || "GDOP failed");
      state.gdopData = { data, selected: new Set(selected) };
      const r = data.report;
      $("kpiGPdop").textContent = r.pdop_3d != null ? r.pdop_3d.toFixed(2) : "N/A";
      $("kpiGGdop").textContent = r.gdop_4d != null ? r.gdop_4d.toFixed(2) : "N/A";
      $("kpiGCrlb3").textContent = r.crlb_3d_known_clock_km != null ? `${r.crlb_3d_known_clock_km.toFixed(1)} km` : "N/A";
      $("kpiGCrlb4").textContent = r.crlb_3d_unknown_clock_km != null ? `${r.crlb_3d_unknown_clock_km.toFixed(1)} km` : "N/A";
      $("kpiGClk").textContent = r.crlb_clock_us != null ? `${r.crlb_clock_us.toFixed(1)} µs` : "N/A";
      $("kpiGRate").textContent = r.rating.split(" ")[0];
      $("kpiGSep").textContent = `min sep ${r.min_separation_deg.toFixed(1)}°`;
      drawMollweideSky("skyMapCanvas", state.catalog, state.gdopData.selected);

      const mapCrlb = new Map(r.pulsars.map((ps) => [ps.name, ps]));
      document.querySelector("#catalogTable tbody").innerHTML = state.catalog.map((ps) => {
        const c = mapCrlb.get(ps.name);
        const on = state.gdopData.selected.has(ps.name);
        return `<tr class="${on ? "active-row" : ""}">
          <td>${ps.name}</td><td>${ps.alias}</td>
          <td class="num">${ps.ra_deg.toFixed(3)}</td>
          <td class="num">${ps.dec_deg.toFixed(3)}</td>
          <td class="num">${(1000 / ps.f0_hz).toFixed(3)}</td>
          <td class="num">${c ? c.crlb_toa_us.toFixed(2) : "—"}</td>
          <td class="num">${c ? c.crlb_range_km.toFixed(2) : "—"}</td>
          <td>${ps.category}</td>
        </tr>`;
      }).join("");
      setStatus("ok", `GDOP ${r.gdop_4d != null ? r.gdop_4d.toFixed(2) : "3D"}`, "gdop");
    } catch {
      setStatus("fault", "GDOP ERROR", "gdop");
    }
  }

  // ---- Theme Switcher (Obsidian Dark / Daylight Light) ----
  function applyTheme(theme) {
    const t = theme === "light" ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", t);
    COL = PALETTES[t];
    try { localStorage.setItem("xnav_theme", t); } catch {}
    document.querySelectorAll("#themeToggle .seg-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.themeVal === t);
    });
    if (state.flightReport) renderFlightCharts();
    if (state.simReport) renderSimCharts();
    if (state.gdopData) drawMollweideSky("skyMapCanvas", state.catalog, state.gdopData.selected);
  }
  document.querySelectorAll("#themeToggle .seg-btn").forEach((b) => {
    b.addEventListener("click", () => applyTheme(b.dataset.themeVal));
  });
  applyTheme(document.documentElement.getAttribute("data-theme") === "light" ? "light" : "dark");

  // ---- Wire Controls ----
  document.querySelectorAll(".nav-tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".nav-tab").forEach((b) => { b.classList.remove("active"); b.setAttribute("aria-selected", "false"); });
      document.querySelectorAll(".panel-view").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active"); btn.setAttribute("aria-selected", "true");
      state.activeTab = btn.dataset.tab;
      $("tab-" + btn.dataset.tab).classList.add("active");
      restoreTabStatus(state.activeTab);
      requestAnimationFrame(() => {
        if (btn.dataset.tab === "flight") renderFlightCharts();
        if (btn.dataset.tab === "deepspace") { state.simReport ? renderSimCharts() : runSim(); }
        if (btn.dataset.tab === "gdop") { state.gdopData ? drawMollweideSky("skyMapCanvas", state.catalog, state.gdopData.selected) : runGdop(); }
      });
    });
  });

  // Direct drag-to-wipe right on the waterfall canvas!
  {
    const wfCv = $("wfCanvas");
    let wiping = false;
    function updateWipeFromPointer(e) {
      if (state.wfMode !== "wipe") return;
      const r = wfCv.getBoundingClientRect();
      const padL = 44, padR = 46;
      const frac = Math.max(0, Math.min(1, (e.clientX - r.left - padL) / Math.max(10, r.width - padL - padR)));
      state.wfWipe = frac;
      $("wfWipeSlider").value = Math.round(frac * 100);
      drawWaterfallMaster();
    }
    wfCv.addEventListener("pointerdown", (e) => { if (state.wfMode === "wipe") { wiping = true; wfCv.setPointerCapture(e.pointerId); updateWipeFromPointer(e); } });
    wfCv.addEventListener("pointermove", (e) => { if (wiping) updateWipeFromPointer(e); });
    wfCv.addEventListener("pointerup", () => { wiping = false; });
  }

  $("flightPosErr").addEventListener("input", (e) => {
    $("flightPosErrVal").textContent = `${e.target.value} km`;
    document.querySelectorAll("#initPresets .seg-chip").forEach((c) => c.classList.toggle("active", c.dataset.pos === e.target.value));
  });
  $("flightVelErr").addEventListener("input", (e) => ($("flightVelErrVal").textContent = `${e.target.value} m/s`));
  $("simArea").addEventListener("input", (e) => ($("simAreaVal").textContent = `${Number(e.target.value).toLocaleString()} cm²`));
  $("simPosErr").addEventListener("input", (e) => ($("simPosErrVal").textContent = `${Number(e.target.value).toLocaleString()} km`));

  document.querySelectorAll("#initPresets .seg-chip").forEach((c) => {
    c.addEventListener("click", () => {
      document.querySelectorAll("#initPresets .seg-chip").forEach((x) => x.classList.remove("active"));
      c.classList.add("active");
      $("flightPosErr").value = c.dataset.pos; $("flightPosErrVal").textContent = `${c.dataset.pos} km`;
      $("flightVelErr").value = c.dataset.vel; $("flightVelErrVal").textContent = `${c.dataset.vel} m/s`;
    });
  });

  document.querySelectorAll("#wfModeToggle .seg-btn").forEach((b) => {
    b.addEventListener("click", () => {
      document.querySelectorAll("#wfModeToggle .seg-btn").forEach((x) => x.classList.remove("active"));
      b.classList.add("active");
      state.wfMode = b.dataset.wfmode;
      drawWaterfallMaster();
    });
  });
  $("wfWipeSlider").addEventListener("input", (e) => {
    state.wfWipe = Number(e.target.value) / 100;
    drawWaterfallMaster();
  });

  document.querySelectorAll("#obsModeToggle .seg-btn").forEach((b) => {
    b.addEventListener("click", () => {
      document.querySelectorAll("#obsModeToggle .seg-btn").forEach((x) => x.classList.remove("active"));
      b.classList.add("active");
      state.obsMode = b.dataset.obsmode;
      renderFlightCharts();
    });
  });

  document.querySelectorAll("#simScaleToggle .seg-btn").forEach((b) => {
    b.addEventListener("click", () => {
      document.querySelectorAll("#simScaleToggle .seg-btn").forEach((x) => x.classList.remove("active"));
      b.classList.add("active");
      state.simScale = b.dataset.scale;
      renderSimCharts();
    });
  });

  document.querySelectorAll("#camPresetsFlight .seg-btn").forEach((b) => {
    b.addEventListener("click", () => {
      document.querySelectorAll("#camPresetsFlight .seg-btn").forEach((x) => x.classList.remove("active"));
      b.classList.add("active");
      const m = b.dataset.cam;
      if (m === "iso") { state.camFlight.yaw = 0.72; state.camFlight.pitch = 0.44; }
      if (m === "polar") { state.camFlight.yaw = 0.0; state.camFlight.pitch = 1.44; }
      if (m === "eq") { state.camFlight.yaw = 0.0; state.camFlight.pitch = 0.04; }
      if (m === "los" && state.flightReport) {
        const ra = state.flightReport.pulsar.ra_deg * Math.PI / 180;
        const dec = state.flightReport.pulsar.dec_deg * Math.PI / 180;
        state.camFlight.yaw = Math.PI / 2 - ra;
        state.camFlight.pitch = dec;
      }
      renderFlightCharts();
    });
  });

  $("btnAnimFlight").addEventListener("click", () => {
    state.camFlight.playing = !state.camFlight.playing;
    $("btnAnimFlight").textContent = state.camFlight.playing ? "⏸" : "▶";
  });
  $("btnAnimSim").addEventListener("click", () => {
    state.camSim.playing = !state.camSim.playing;
    $("btnAnimSim").textContent = state.camSim.playing ? "⏸" : "▶";
  });

  const scDefaults = {
    mars: { area: 1800, err: 2500, dwell: 3600, out: 3 },
    aditya_l1: { area: 1800, err: 1500, dwell: 2400, out: 2 },
    lunar: { area: 1800, err: 1200, dwell: 1800, out: 2 },
    leo: { area: 1800, err: 500, dwell: 300, out: 2 },
  };
  document.querySelectorAll("#scenarioButtons .preset-card").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#scenarioButtons .preset-card").forEach((x) => x.classList.remove("active"));
      btn.classList.add("active");
      state.selectedScenario = btn.dataset.sc;
      const d = scDefaults[state.selectedScenario];
      $("simArea").value = d.area; $("simAreaVal").textContent = `${d.area.toLocaleString()} cm²`;
      $("simPosErr").value = d.err; $("simPosErrVal").textContent = `${d.err.toLocaleString()} km`;
      $("simDwell").value = d.dwell; $("simOutliers").value = d.out;
      runSim();
    });
  });

  $("btnRunFlight").addEventListener("click", runFlight);
  $("btnRunSim").addEventListener("click", runSim);
  $("btnRunGdop").addEventListener("click", runGdop);

  bind3DControls("orbit3dFlight", state.camFlight, renderFlightCharts);
  bind3DControls("orbit3dSim", state.camSim, renderSimCharts);

  bindChartHover("roemerFlight", "tipRoemer",
    () => state.flightReport?.solution.epochs || [],
    (e) => e.t_rel_min,
    (e) => state.obsMode === "doppler"
      ? `t = ${e.t_rel_min.toFixed(1)} min<br>Photon v: <b>${e.meas_doppler_kms.toFixed(3)} km/s</b><br>Truth v:  ${(e.truth_doppler_kms ?? 0).toFixed(3)} km/s`
      : `t = ${e.t_rel_min.toFixed(1)} min<br>Photon Δt: <b>${e.meas_roemer_ms.toFixed(3)} ms</b><br>Truth Δt:  ${(e.truth_roemer_ms ?? 0).toFixed(3)} ms<br>Residual:  ${e.post_fit_residual_us.toFixed(1)} µs`,
    (v) => (state.hoverFlightObs = v), renderFlightCharts);

  bindChartHover("residFlight", "tipResid",
    () => state.flightReport?.solution.epochs || [],
    (e) => e.t_rel_min,
    (e) => `t = ${e.t_rel_min.toFixed(1)} min<br>Residual: <b>${e.post_fit_residual_us.toFixed(1)} µs</b><br>1σ CRLB:  ±${e.toa_sigma_us.toFixed(1)} µs<br>Radial Δ: ${(e.err_radial_km ?? 0).toFixed(2)} km`,
    (v) => (state.hoverFlightResid = v), renderFlightCharts);

  bindChartHover("profileFlight", "tipProfile",
    () => (state.flightReport ? state.flightReport.template_phase.map((ph, i) => ({ ph, cnt: state.flightReport.template_counts[i] })) : []),
    (d) => d.ph,
    (d) => `Phase: <b>${d.ph.toFixed(3)} cyc</b><br>Counts: ${Math.round(d.cnt).toLocaleString()}`,
    (v) => (state.hoverFlightProf = v), renderFlightCharts);

  bindChartHover("simConvChart", "tipSimConv",
    () => state.simReport?.solution.epochs || [],
    (e) => e.t_rel_min / 60,
    (e) => `t = ${(e.t_rel_min / 60).toFixed(1)} hr · ${e.pulsar_name}<br>3D Error: <b>${(e.err_3d_km ?? 0).toFixed(2)} km</b><br>3σ Bound: ${e.sigma3_pos_3d_km.toFixed(2)} km${e.rejected_outlier ? '<br><span style="color:var(--crimson)">GATED 15σ SPIKE</span>' : ""}`,
    (v) => (state.hoverSimConv = v), renderSimCharts);

  // Re-render crisply on window resize
  const ro = new ResizeObserver(() => {
    if ($("tab-flight").classList.contains("active")) renderFlightCharts();
    if ($("tab-deepspace").classList.contains("active")) renderSimCharts();
    if ($("tab-gdop").classList.contains("active") && state.gdopData) {
      drawMollweideSky("skyMapCanvas", state.catalog, state.gdopData.selected);
    }
  });
  ro.observe(document.body);

  function selectPreset(p) {
    if (!p) return;
    state.activePresetId = p.id;
    document.querySelectorAll("#presetCards .preset-card").forEach((el) => el.classList.toggle("active", el.dataset.id === p.id));
    $("flightEventFits").value = p.event_fits || "";
    $("flightTruthOrb").value = p.truth_orb || "";
    $("flightPulsar").value = p.pulsar_name || "Crab Pulsar (Jan 2016)";
    $("flightSlice").value = p.slice_sec || 60;
    $("flightMinPhotons").value = p.min_photons || 15000;
    $("flightEmin").value = p.emin_kev != null ? p.emin_kev : "";
    $("flightEmax").value = p.emax_kev != null ? p.emax_kev : "";
    const pos = p.default_init_pos_km || 500;
    const vel = p.default_init_vel_ms || 50;
    $("flightPosErr").value = pos; $("flightPosErrVal").textContent = `${pos} km`;
    $("flightVelErr").value = vel; $("flightVelErrVal").textContent = `${vel} m/s`;
    document.querySelectorAll("#initPresets .seg-chip").forEach((c) => c.classList.toggle("active", Number(c.dataset.pos) === pos));
  }

  async function boot() {
    const [hResp, cResp] = await Promise.all([fetch("/api/health"), fetch("/api/catalog")]);
    const health = await hResp.json();
    state.presets = health.presets || [];
    state.ephemDetected = health.ephem_detected || null;
    state.catalog = await cResp.json();

    $("presetCards").innerHTML = state.presets.map((p) => `
      <button class="preset-card" data-id="${p.id}">
        <div class="pc-top">
          <strong>${p.id.includes("laxpc") ? "AstroSat Crab · LAXPC" : "AstroSat Crab · CZTI"}</strong>
          <span class="pc-tag ${p.available ? (p.id.includes("laxpc") ? "cyan" : "emerald") : ""}">${p.available ? (p.id.includes("laxpc") ? "25.8M PH" : "20–100 keV") : "OFFLINE"}</span>
        </div>
        <div class="pc-meta">${p.id.includes("laxpc") ? "9000000252 · Jan 2016 · 1.25 orb" : "9000002432 · Oct 2018 · 1.89 orb"}</div>
      </button>
    `).join("");

    document.querySelectorAll("#presetCards .preset-card").forEach((el) => {
      el.addEventListener("click", () => {
        const p = state.presets.find((x) => x.id === el.dataset.id);
        selectPreset(p);
        if (p && p.available) runFlight();
      });
    });

    const defaultCons = new Set(["PSR B0531+21", "PSR B1937+21", "PSR B1821-24", "PSR J0437-4715"]);
    $("pulsarChecklist").innerHTML = state.catalog.map((ps) => `
      <label class="beacon-item">
        <input type="checkbox" value="${ps.name}" ${defaultCons.has(ps.name) ? "checked" : ""} />
        <span class="b-name">${ps.name}</span>
        <span class="b-per">${(1000 / ps.f0_hz).toFixed(2)} ms</span>
      </label>
    `).join("");

    const firstAvail = state.presets.find((p) => p.available) || state.presets[0];
    if (firstAvail) {
      selectPreset(firstAvail);
      if (firstAvail.available) runFlight();
    }
  }

  boot();
})();
