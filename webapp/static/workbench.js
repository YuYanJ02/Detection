/* 多潜在目标观测分析 - 前端交互与 Plotly 3D / 演化图轮播 */
(function () {
  "use strict";

  const $ = (id) => document.getElementById(id);
  const scene = makeOrbitView($("scene"));
  const dark = () => document.documentElement.dataset.theme === "dark";
  const tone = () => dark()
    ? {blue:"#77aaff",red:"#ffa26b",grid:"#283b55",ink:"#adbeda",bg:"#111e31"}
    : {blue:"#275fe7",red:"#d55b29",grid:"#e7ecf4",ink:"#61718a",bg:"#fff"};
  const browserMode = document.documentElement.hasAttribute("data-browser");
  let worker;
  const csvUrls = [];
  function stopWorker() {
    if (worker) worker.terminate();
    worker = null;
  }
  let generation = 0;
  let axesMode = false;
  let preview;
  function updateControls() {
    const hasMany = doneTargets().length > 1;
    for (const id of ["btn-prev","btn-next","btn-play","play-speed"]) $(id).disabled = !hasMany;
  }
  async function showPreview() {
    const token = generation;
    try {
      if (!preview) {
        const res = await fetch(browserMode ? "webapp/static/synthetic-preview.json?v=4" : "/static/synthetic-preview.json?v=4");
        if (!res.ok) throw Error("预览不可用");
        preview = await res.json();
      }
      if (generation !== token || state.jobId) return;
      state.job = preview;
      state.playing = false;
      state.selectedId = preview.targets[0].index;
      updatePlayButton();
      $("preview-label").classList.remove("hidden");
      $("data-note").textContent = "示例预览使用合成的 24 h 观测轨道和 4 个模拟目标，扫描步长 300 s。运行示例按当前配置重算 1 h。";
      renderTargetList(preview);
      syncSelection(preview);
    } catch (error) {
      if (generation === token) $("data-note").textContent = "无法读取预览，请上传 CSV 或运行示例。";
      console.warn(error);
    }
  }
  const AVOID_BODIES = [
    { key: "sun", label: "太阳", color: "#F59E0B", fill: "rgba(245,158,11,0.18)" },
    { key: "earth", label: "地球", color: "#10B981", fill: "rgba(16,185,129,0.18)" },
    { key: "moon", label: "月球", color: "#8B5CF6", fill: "rgba(139,92,246,0.18)" },
  ];
  const state = {
    jobId: null,
    pollTimer: null,
    job: null,
    selectedId: null,
    playing: true,
    playTimer: null,
    playSpeed: 4000,
    last3DSignature: "",
    lastListSignature: "",
    metaSignature: "",
    plotlyReady: false,
    rollingKey: null,
    rollingToken: 0,
    rollingCache: new Map(),
  };

  // ---------- 基础工具 ----------
  function esc(v) {
    return String(v == null ? "" : v)
      .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
  }
  function fmt(v, digits = 2) {
    if (v === null || v === undefined || v === "") return "—";
    const n = Number(v);
    if (!Number.isFinite(n)) return "—";
    return n.toFixed(digits);
  }
  function fmtVec(arr, digits = 2) {
    if (!Array.isArray(arr)) return "—";
    return arr.map((v) => fmt(v, digits)).join(", ");
  }
  function showFormError(msg) {
    const el = $("form-error");
    el.textContent = msg || "";
    el.classList.toggle("hidden", !msg);
  }
  function setRunDisabled(disabled, text) {
    const b = $("btn-run");
    b.disabled = !!disabled;
    b.querySelector("span").textContent = text || (disabled ? "计算中…" : "开始计算");
    $("btn-sample").disabled = !!disabled;
  }
  function updatePlayButton() {
    $("btn-play").textContent = state.playing ? "暂停轮播" : "开始轮播";
  }
  function doneTargets() {
    const arr = (state.job && state.job.targets) ? state.job.targets : [];
    return arr.filter((t) => t && t.status === "done" && (t.figure_url || t.previewSeries));
  }
  function selectedTarget() {
    const done = doneTargets();
    return done.find((t) => t.index === state.selectedId) || null;
  }

  // ---------- 任务轮询 ----------
  function stopPolling() {
    if (state.pollTimer) { clearTimeout(state.pollTimer); state.pollTimer = null; }
  }
  function resetUI() {
    generation++;
    stopWorker();
    csvUrls.splice(0).forEach(url => URL.revokeObjectURL(url));
    $("preview-label").classList.add("hidden");
    $("progress-panel").classList.add("hidden");
    $("data-note").textContent = "";
    $("figure-link").classList.add("hidden");
    $("magnitude-chart").classList.add("hidden");
    $("orbit-frame").disabled = true;
    scene.update(null,null);
    stopPolling();
    if (state.playTimer) { clearTimeout(state.playTimer); state.playTimer = null; }
    state.jobId = null;
    state.job = null;
    state.selectedId = null;
    state.last3DSignature = "";
    state.lastListSignature = "";
    state.metaSignature = "";
    state.playing = true;
    updatePlayButton();
    showFormError("");
    $("progress-bar").style.width = "0%";
    $("progress-text").textContent = "等待上传数据或加载示例...";
    $("job-meta").innerHTML = "";
    $("target-list").innerHTML = '<div class="muted">暂无数据</div>';
    $("target-count").textContent = "0";
    $("job-status-badge").textContent = "未开始";
    $("job-status-badge").className = "badge muted-badge";
    const img = $("evo-img");
    img.classList.add("hidden");
    img.removeAttribute("src");
    $("figure-placeholder").classList.remove("hidden");
    $("figure-placeholder").textContent = "等待计算完成后显示演化图";
    $("figure-loading").classList.add("hidden");
    $("figure-caption").textContent = "—";
    clearFigureLegend();
    $("carousel-index").textContent = "0 / 0";
    $("scan-csv-link").classList.add("hidden");
    $("summary-name").textContent = "—";
    $("summary-content").innerHTML = '<div class="muted">等待选择目标</div>';
    const bgSourceEl = $("background-source");
    if (bgSourceEl) { bgSourceEl.innerHTML = ""; bgSourceEl.classList.add("hidden"); }
    clearRollingCharts();
    const orbitEl = $("orbit-3d");
    if (window.Plotly) { try { Plotly.purge(orbitEl); } catch (e) {} }
    orbitEl.innerHTML = '<div class="placeholder">等待轨道数据...</div>';
    state.plotlyReady = false;
    updateControls();
    setAxes(false);
  }

  async function startJobRequest(url, options, btn) {
    resetUI();
    const token = generation;
    $("progress-panel").classList.remove("hidden");
    $("progress-panel").querySelector("details").open = false;
    showFormError("");
    if (browserMode) {
      runInBrowser(options.body, url === "/api/sample", token);
      return;
    }
    setRunDisabled(true, "上传/计算中...");
    $("job-status-badge").textContent = "排队中";
    $("job-status-badge").className = "badge muted-badge";
    $("progress-text").textContent = "正在上传文件并创建任务...";
    try {
      const res = await fetch(url, options);
      const text = await res.text();
      let data = null;
      try { data = JSON.parse(text); } catch (e) { data = null; }
      if (generation !== token) return;
      if (!res.ok || !data || !data.job_id) {
        throw new Error((data && data.error) || `请求失败（HTTP ${res.status}）`);
      }
      state.jobId = data.job_id;
      setRunDisabled(true, "计算中...");
      pollJob(state.jobId);
    } catch (err) {
      if (generation !== token) return;
      setRunDisabled(false);
      let msg = (err && err.message) ? err.message : String(err);
      if (/Failed to fetch|NetworkError|Load failed/i.test(msg)) {
        msg = "无法连接 " + location.origin + "，请检查本地 Flask 服务是否正在运行。";
      }
      showFormError(msg);
      $("progress-text").textContent = "任务创建失败。";
      $("job-status-badge").textContent = "失败";
      $("job-status-badge").className = "badge err";
    }
  }

  function runInBrowser(form, sample, token) {
    setRunDisabled(true);
    state.jobId = "browser-" + token;
    const job = {status:"running", targets:[], stage:"正在加载计算环境，首次运行请稍候…"};
    function update(changes) {
      if (generation !== token) return;
      if (changes.targets) {
        for (const t of changes.targets) {
          if (!t.csv) continue;
          t.scan_csv_url = URL.createObjectURL(new Blob([t.csv], {type:"text/csv;charset=utf-8"}));
          csvUrls.push(t.scan_csv_url);
          delete t.csv;
        }
      }
      state.job = Object.assign(job, changes);
      if (["done", "error"].includes(job.status)) {
        stopWorker();
        setRunDisabled(false);
      }
      renderJob(job);
    }
    update({});
    try {
      worker = new Worker("analysis-worker.js?v=" + document.documentElement.dataset.browser);
      worker.onmessage = e => update(e.data);
      worker.onerror = e => update({status:"error", error:e.message || "计算环境启动失败，请检查网络或改用本机版。"});
      worker.postMessage({sample, form:Object.fromEntries(form)});
    } catch (e) {
      update({status:"error", error:e.message});
    }
  }

  async function pollJob(jobId) {
    if (state.jobId !== jobId) return;
    try {
      const res = await fetch(`/api/jobs/${jobId}`, { cache: "no-store" });
      const text = await res.text();
      let data = null;
      try { data = JSON.parse(text); } catch (e) { data = null; }
      if (state.jobId !== jobId) return;
      if (!res.ok || !data) {
        throw new Error((data && data.error) || `状态请求失败（HTTP ${res.status}）`);
      }
      showFormError("");
      state.job = data;
      renderJob(data);
      if (data.status === "done" || data.status === "error") {
        setRunDisabled(false);
        stopPolling();
      } else {
        state.pollTimer = setTimeout(() => pollJob(jobId), 900);
      }
    } catch (err) {
      if (state.jobId !== jobId) return;
      showFormError("获取任务状态失败：" + (err.message || err));
      state.pollTimer = setTimeout(() => pollJob(jobId), 2500);
    }
  }

  // ---------- 任务状态渲染 ----------
  function renderJob(data) {
    const prog = Math.max(0, Math.min(1, Number(data.progress || 0)));
    $("progress-bar").style.width = (prog * 100).toFixed(1) + "%";
    let statusText = "计算中";
    let badgeClass = "badge";
    if (data.status === "queued") { statusText = "排队中"; badgeClass = "badge muted-badge"; }
    else if (data.status === "running") { statusText = `计算中 ${Math.round(prog * 100)}%`; }
    else if (data.status === "done") { statusText = "已完成"; badgeClass = "badge ok"; }
    else if (data.status === "error") { statusText = "失败"; badgeClass = "badge err"; }
    const badge = $("job-status-badge");
    badge.textContent = statusText;
    badge.className = badgeClass;
    let ptext = data.stage || "";
    if (data.status === "error" && data.error) ptext = "错误：" + data.error;
    if (data.status === "done" && data.elapsed_s != null) ptext = `计算完成，用时 ${fmt(data.elapsed_s, 1)} s`;
    $("progress-text").textContent = ptext;

    renderMeta(data);
    renderTargetList(data);
    syncSelection(data);
    render3DIfNeeded(data);

    if (data.status === "error") {
      showFormError(data.error || "计算失败，请查看服务端输出。");
    }
  }

  function renderMeta(data) {
    const sig = JSON.stringify([
      data.observer ? [data.observer.utc_start, data.observer.n_samples, data.observer.duration_h, data.observer.time_source] : null,
      data.ephemeris || null,
      data.params_effective || null,
      data.n_targets_total, data.elapsed_s, data.error
    ]);
    if (sig === state.metaSignature) return;
    state.metaSignature = sig;
    if (!data.observer && !data.params_effective) {
      $("job-meta").innerHTML = "";
      const bgEl = $("background-source");
      if (bgEl) { bgEl.innerHTML = ""; bgEl.classList.add("hidden"); }
      return;
    }
    const tiles = [];
    const addTile = (label, value, wide = false) => tiles.push({ label, value, wide });
    if (data.observer) {
      addTile("UTC 起始", data.observer.utc_start, true);
      addTile("观测时长", `${fmt(data.observer.duration_h, 3)} h · ${Number(data.observer.n_samples).toLocaleString()} 点`);
    }
    if (data.n_targets_total != null) addTile("候选目标数", String(data.n_targets_total));
    if (data.params_effective) {
      const p = data.params_effective;
      addTile("卫星光度参数",
        `有效反射面积 ${fmt(p.arhou, 4)} · 镜面反射系数 ${fmt(p.aspec, 3)} · 漫反射系数 ${fmt(p.adiff, 3)}`, true);
      addTile("扫描 / 窗口", `${fmt(p.epoch_step_s, 1)} s / ${fmt(p.window_s, 0)} s`);
      addTile("SNR 阈值", fmt(p.snr_threshold, 2));
      addTile("最大帧数", p.max_frames == null ? "不限" : `${p.max_frames} 帧`);
      addTile("规避角 日/地/月",
        `${fmt(p.sun_avoid_deg, 1)}° / ${fmt(p.earth_avoid_deg, 1)}° / ${fmt(p.moon_avoid_deg, 1)}°`, true);
    }
    const html = tiles.map((t) => `<div class="info-tile${t.wide ? " wide" : ""}">
      <span class="info-k">${esc(t.label)}</span><span class="info-v">${esc(t.value)}</span>
    </div>`).join("");
    $("job-meta").innerHTML = html;

    const bgEl = $("background-source");
    if (bgEl) {
      const bg = data.params_effective && data.params_effective.background;
      if (bg) {
        const prefix = bg.mode === "zodiacal" ? "黄道光背景来源：" : "背景噪声来源：";
        const link = bg.url
          ? `<a href="${esc(bg.url)}" target="_blank" rel="noopener">${esc(bg.source || bg.url)}</a>`
          : esc(bg.source || "—");
        const extra = bg.mode === "zodiacal"
          ? `（插值 + 暗电流 ${fmt(bg.dark_current_e_per_s_pixel, 2)} e-/s/px，读出噪声 ${fmt(bg.read_noise_e, 1)} e-）`
          : `（暗电流 ${fmt(bg.dark_current_e_per_s_pixel, 2)} e-/s/px，读出噪声 ${fmt(bg.read_noise_e, 1)} e-）`;
        bgEl.innerHTML = `${prefix}${link}${esc(extra)}`;
        bgEl.classList.remove("hidden");
      } else {
        bgEl.innerHTML = "";
        bgEl.classList.add("hidden");
      }
    }
  }

  function renderTargetList(data) {
    const targets = (data && data.targets) ? data.targets : [];
    const sig = JSON.stringify(targets.map((t) => [t.index, t.status, t.name, t.summary ? [t.summary.app_mag_min, t.summary.m_lim_max] : null])) + "|" + state.selectedId;
    const listKey = sig + "|" + data.status;
    if (listKey === state.lastListSignature) return;
    state.lastListSignature = listKey;
    const el = $("target-list");
    $("target-count").textContent = targets.length ? `${targets.length} / ${data.n_targets_total || "?"}` : `0 / ${data.n_targets_total || "?"}`;
    if (!targets.length) {
      el.innerHTML = data && data.status === "running"
        ? '<div class="empty-state">正在计算，完成后会显示在这里…</div>'
        : '<div class="empty-state">暂无候选目标</div>';
      return;
    }
    el.innerHTML = targets.map((t) => {
      if (t.status === "error") {
        return `<div class="target-item error" data-index="${t.index}" title="${esc(t.error || "失败")}">
          <div class="t-index">!</div>
          <div class="t-main">
            <div class="t-name">${esc(t.name || "Target")}</div>
            <div class="t-sub">计算失败：${esc((t.error || "").slice(0, 60))}</div>
          </div>
          <div class="t-badge">失败</div></div>`;
      }
      const s = t.summary || {};
      const active = t.index === state.selectedId ? " active" : "";
      return `<div role="button" tabindex="0" aria-pressed="${active ? "true" : "false"}" class="target-item${active}" data-index="${t.index}">
        <div class="t-index">${String(t.index).padStart(2, "0")}</div>
        <div class="t-main">
          <div class="t-name">${esc(t.name || "Target")}</div>
          <div class="t-metrics">
            <span class="t-metric blue"><i></i>视星等 ${fmt(s.app_mag_min, 2)}–${fmt(s.app_mag_max, 2)}</span>
            <span class="t-metric red"><i></i>极限星等 ${fmt(s.m_lim_min, 2)}–${fmt(s.m_lim_max, 2)}</span>
          </div>
        </div>
        <div class="t-right">
          <span class="t-badge">${s.n_epochs ? esc(s.n_epochs) + " 历元" : ""}</span>
          <span class="t-arrow">›</span>
        </div>
      </div>`;
    }).join("");
  }

  // ---------- 选择 / 轮播 ----------
  function syncSelection(data) {
    updateControls();
    const done = doneTargets();
    if (!done.length) {
      $("carousel-index").textContent = "0 / 0";
      $("figure-caption").textContent = data && data.status === "error" ? "计算失败" : "等待首个候选目标...";
      if (data?.status === "error" || data?.status === "done") {
        const msg = data.status === "error" ? "计算失败，请查看任务详情" : "没有可用的观测结果";
        $("figure-caption").textContent = msg;
        $("figure-placeholder").textContent = msg;
        clearRollingCharts(msg);
      }
      return;
    }
    const exists = done.some((t) => t.index === state.selectedId);
    if (!exists) {
      state.selectedId = done[0].index;
      renderTargetList(data);
    }
    renderSelection();
    if (!state.playTimer && state.playing) schedulePlay();
  }

  function renderSelection() {
    const done = doneTargets();
    if (!done.length) return;
    const pos = Math.max(0, done.findIndex((t) => t.index === state.selectedId));
    const target = done[pos];
    if (!target) return;
    $("carousel-index").textContent = `${pos + 1} / ${done.length}`;
    $("figure-caption").textContent = `#${target.index} · ${target.name}`;
    renderFigureLegend(target);
    renderSummary(target);
    renderRollingCharts(target);
    render3DIfNeeded(state.job);

    const scan = $("scan-csv-link");
    scan.classList.toggle("hidden", !target.scan_csv_url);
    if (target.scan_csv_url) {
      scan.href = target.scan_csv_url;
      scan.download = "epoch_scan_target_" + String(target.index).padStart(3,"0") + ".csv";
    }
    const link = $("figure-link");
    link.classList.toggle("hidden", !target.figure_url);
    if (target.figure_url) link.href = target.figure_url;
  }

  function showOriginalFigure(target) {
    $("magnitude-chart").classList.add("hidden");
    $("figure-loading").classList.add("hidden");
    const image=$("evo-img"), placeholder=$("figure-placeholder");
    if (!target.figure_url) {
      placeholder.classList.remove("hidden");
      placeholder.textContent = "暂无星等数据";
      return;
    }
    placeholder.classList.add("hidden");
    image.onerror=()=>{
      image.classList.add("hidden");
      placeholder.classList.remove("hidden");
      placeholder.textContent="原图暂不可用";
    };
    image.src=target.figure_url;
    image.classList.remove("hidden");
  }

  function selectByPos(pos, resetTimer = true) {
    const done = doneTargets();
    if (!done.length) return;
    const n = done.length;
    const p = ((pos % n) + n) % n;
    state.selectedId = done[p].index;
    state.lastListSignature = "";  // 触发列表高亮刷新
    renderTargetList(state.job);
    renderSelection();
    if (resetTimer) schedulePlay();
  }
  function stepSelection(delta) {
    const done = doneTargets();
    if (done.length <= 1) return;
    const cur = done.findIndex((t) => t.index === state.selectedId);
    selectByPos((cur < 0 ? 0 : cur) + delta, true);
  }
  function schedulePlay() {
    if (state.playTimer) { clearTimeout(state.playTimer); state.playTimer = null; }
    if (!state.playing) return;
    const done = doneTargets();
    if (done.length <= 1) return;
    state.playTimer = setTimeout(() => {
      state.playTimer = null;
      if (!state.playing) return;
      stepSelection(1);
    }, state.playSpeed);
  }

  // ---------- 主图图例（在图像外侧的独立图例行） ----------
  function clearFigureLegend() {
    const el = $("figure-legend");
    if (el) el.innerHTML = "";
  }
  function renderFigureLegend(target) {
    const el = $("figure-legend");
    if (!el) return;
    const s = (target && target.summary) || {};
    const p = (state.job && state.job.params_effective) || {};
    const items = [
      `<span class="rleg-item" style="color:${tone().blue}"><i class="solid"></i>目标视星等</span>`,
      `<span class="rleg-item" style="color:${tone().red}"><i class="solid"></i>极限星等 · SNR ${fmt(p.snr_threshold, 2)}</span>`,
    ];
    AVOID_BODIES.forEach((b) => {
      const thr = Number(p[`${b.key}_avoid_deg`] || 0);
      if (thr <= 0) return;
      const cnt = s[`${b.key}_violated_epochs`];
      const hasViolation = cnt === undefined ? true : Number(cnt) > 0;
      if (!hasViolation) return;
      items.push(`<span class="rleg-item" style="color:${b.color}"><i class="dashed"></i>${esc(b.label)}规避区 ≤${fmt(thr, 1).replace(/\.0$/, "")}°</span>`);
    });
    el.innerHTML = items.join("");
  }

  // ---------- 单帧曝光时间 / 可叠帧数滚动图 ----------
  function clearRollingChart(elId, text) {
    const el = $(elId);
    if (!el) return;
    if (window.Plotly) { try { Plotly.purge(el); } catch (e) {} }
    el.classList.remove("rolling-loading");
    el.innerHTML = `<div class="placeholder">${esc(text)}</div>`;
  }
  function clearRollingCharts(text) {
    state.rollingToken++;
    state.rollingKey = null;
    state.rollingCache.clear();
    ["exposure-legend", "frame-legend"].forEach((id) => { const el = $(id); if (el) el.innerHTML = ""; });
    clearRollingChart("exposure-chart", text || "等待单帧曝光时间数据...");
    clearRollingChart("frame-chart", text || "等待可叠帧数数据...");
  }
  function showRollingLoading() {
    [["exposure-chart", "正在加载单帧曝光时间..."], ["frame-chart", "正在加载可叠帧数..."]].forEach(([id, msg]) => {
      const el = $(id);
      if (!el) return;
      if (el.classList.contains("js-plotly-plot") && el.data && el.data.length) {
        el.classList.add("rolling-loading");
      } else {
        el.innerHTML = `<div class="placeholder">${esc(msg)}</div>`;
      }
    });
  }
  function renderRollingCharts(target) {
    if (!window.Plotly || !target) return;
    const key = `${state.jobId}|${target.index}`;
    if (key === state.rollingKey) return;
    state.rollingKey = key;
    const token = ++state.rollingToken;
    $("evo-img").classList.add("hidden");
    $("figure-placeholder").classList.add("hidden");
    $("magnitude-chart").classList.add("hidden");
    $("figure-loading").classList.remove("hidden");
    if (target.previewSeries) {
      drawRollingCharts(target.previewSeries);
      return;
    }
    const cached = state.rollingCache.get(key);
    if (cached) {
      drawRollingCharts(cached);
      return;
    }
    const url = target.series_url || `/api/jobs/${state.jobId}/series/${target.index}`;
    showRollingLoading();
    fetch(url, { cache: "no-store" })
      .then(async (res) => {
        let data = null;
        try { data = await res.json(); } catch (e) { data = null; }
        if (!res.ok || !data) {
          throw new Error((data && data.error) || `请求失败（HTTP ${res.status}）`);
        }
        return data;
      })
      .then((data) => {
        if (token !== state.rollingToken) return;
        if (!Array.isArray(data.epoch_h) || !data.epoch_h.length) {
          throw new Error("该目标没有可用的逐历元曝光/帧数数据。");
        }
        state.rollingCache.set(key, data);
        drawRollingCharts(data);
      })
      .catch((err) => {
        if (token !== state.rollingToken) return;
        state.rollingKey = null;
        const msg = "滚动图加载失败：" + (err && err.message ? err.message : err);
        showOriginalFigure(target);
        clearRollingChart("exposure-chart", msg);
        clearRollingChart("frame-chart", msg);
      });
  }

  function rollingLayout(xArr, yMin, yMax, pointAnn, showLegend) {
    const span = Math.max(1e-9, yMax - yMin);
    const lo = Math.max(0, yMin - 0.12 * span);
    const hi = yMax + 0.26 * span;
    const xMin = Math.min.apply(null, xArr);
    const xMax = Math.max.apply(null, xArr);
    const xPad = Math.max(1e-6, (xMax - xMin) * 0.02);
    const chartEl = $("exposure-chart");
    const chartHeight = chartEl.clientHeight || 255;
    return {
      margin: { l: 46, r: 18, t: 16, b: 52 },
      height: chartHeight,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(0,0,0,0)",
      showlegend: false,
      hovermode: "closest",
      dragmode: false,
      font: { family: '"Microsoft YaHei", "微软雅黑", sans-serif', color: tone().ink },
      xaxis: {
        range: [xMin - xPad, xMax + xPad],
        title: { text: "观测起始历元 / h", font: { size: 12, color: tone().ink } },
        gridcolor: tone().grid,
        zeroline: false,
        showline: true,
        linecolor: tone().grid,
        linewidth: 1,
        ticks: "outside",
        ticklen: 4,
        tickfont: { size: 11, color: tone().ink },
        automargin: true,
      },
      yaxis: {
        range: [lo, hi],
        gridcolor: tone().grid,
        zeroline: false,
        showline: true,
        linecolor: tone().grid,
        linewidth: 1,
        ticks: "outside",
        ticklen: 4,
        tickfont: { size: 11, color: tone().ink },
        automargin: true,
      },
      annotations: [pointAnn],
    };
  }

  function extremeAnnotation(pt, xArr, valueText, color) {
    const xMin = Math.min.apply(null, xArr);
    const xMax = Math.max.apply(null, xArr);
    const rel = xMax > xMin ? (pt.epoch_h - xMin) / (xMax - xMin) : 0;
    const goLeft = rel > 0.55;
    return {
      x: pt.epoch_h,
      y: pt.value,
      xref: "x",
      yref: "y",
      ax: goLeft ? -28 : 28,
      ay: -32,
      xanchor: goLeft ? "right" : "left",
      text: valueText,
      showarrow: true,
      arrowhead: 0,
      arrowwidth: 1.4,
      arrowcolor: color,
      font: { size: 12, color: color, family: '"Microsoft YaHei", "微软雅黑", sans-serif' },
      bgcolor: tone().bg,
      borderpad: 1,
    };
  }

  function drawRollingCharts(data) {
    const x = data.epoch_h || [];
    const exp = data.exposure_s || [];
    const frames = data.frame_count || [];
    if (!x.length) return;
    const plotCfg = { responsive: true, displaylogo: false, displayModeBar: false };
    const validNum = (v) => v !== null && v !== undefined && v !== "" && Number.isFinite(Number(v));
    const xVals = x.filter(validNum).map(Number);

    // 天体规避区叠加定义（不同天体不同颜色虚线 + 半透明填充）
    const bodyDefs = AVOID_BODIES.map((b) => ({
      key: b.key, label: b.label, color: b.color, fill: b.fill,
      threshold: Number(data[`${b.key}_avoid_deg`] || 0),
      mask: data[`${b.key}_violated`] || [],
    }));
    const activeOverlays = bodyDefs.filter((o) => o.threshold > 0 && o.mask.some(Boolean));
    const legendHtml = activeOverlays.map((o) =>
      `<span class="rleg-item" style="color:${o.color}"><i></i>${esc(o.label)}规避区 ≤${fmt(o.threshold, 1).replace(/\.0$/, "")}°</span>`
    ).join("");
    ["exposure-legend", "frame-legend"].forEach((id) => { const el = $(id); if (el) el.innerHTML = legendHtml; });

    function buildOverlayTraces(yArr) {
      return activeOverlays.map((o) => {
        const ym = yArr.map((v, i) => (o.mask[i] ? v : null));
        return {
          type: "scatter", mode: "lines",
          x: x, y: ym, connectgaps: false,
          line: { color: o.color, width: 2.6, dash: "dash" },
          fill: "tozeroy", fillcolor: o.fill,
          name: `${o.label}规避区 (≤${fmt(o.threshold, 1).replace(/\.0$/, "")}°)`,
          showlegend: false, hoverinfo: "skip",
        };
      });
    }

    // Share the original epoch samples and violation masks across the three plots.
    if (Array.isArray(data.app_mag) && Array.isArray(data.m_lim)) {
      const mag = $("magnitude-chart");
      $("figure-loading").classList.add("hidden");
      mag.classList.remove("hidden");
      const layout = rollingLayout(xVals, 0, 1, null, false);
      delete layout.yaxis.range;
      layout.yaxis.autorange = "reversed";
      layout.yaxis.title = {text:"星等 / mag",font:{size:12}};
      layout.yaxis.nticks = 6;
      layout.margin.l = 52;
      layout.height = mag.clientHeight || 255;
      layout.annotations = [];
      layout.hovermode = "x unified";
      layout.hoverlabel = {bgcolor:tone().bg, font:{color:tone().ink}};
      const series = [["目标视星等",data.app_mag,tone().blue],["极限星等",data.m_lim,tone().red]]
        .map(([name,y,color])=>({type:"scatter",mode:"lines",name,x,y,
          line:{width:2.2,color},hovertemplate:"%{y:.3f} mag<extra>"+name+"</extra>"}));
      const overlays=buildOverlayTraces(data.m_lim);
      // Reversed magnitude axis: do not extend the autorange to zero.
      const valid = data.app_mag.concat(data.m_lim).filter(validNum).map(Number);
      if (valid.length && overlays.length) {
        const lo=Math.min(...valid), hi=Math.max(...valid), pad=Math.max(.1,.1*(hi-lo));
        layout.yaxis.autorange=false;
        layout.yaxis.range=[hi+pad,lo-pad];
      }
      Plotly.react(mag,series.concat(overlays),layout,plotCfg);
    } else showOriginalFigure(selectedTarget());
    // 1) 单帧曝光时间
    const expEl = $("exposure-chart");
    const expMin = data.exposure_min || { epoch_h: xVals[0], value: Math.min.apply(null, exp.filter(validNum).map(Number)) };
    const expVals = exp.filter(validNum).map(Number);
    const expYMin = Math.min.apply(null, expVals.concat([expMin.value]));
    const expYMax = Math.max.apply(null, expVals.concat([expMin.value]));
    const expAnn = extremeAnnotation(expMin, xVals, `${fmt(expMin.value, 1)} s @${fmt(expMin.epoch_h, 1)} h`, tone().blue);
    const expLayout = rollingLayout(xVals, expYMin, expYMax, expAnn, false);
    const expTraces = [
      {
        type: "scatter", mode: "lines",
        x: x, y: exp,
        line: { color: tone().blue, width: 3, shape: "linear" },
        name: "单帧曝光时间", showlegend: false,
        hovertemplate: "观测起始历元 %{x:.2f} h<br>单帧曝光时间 %{y:.2f} s<extra></extra>",
      },
      ...buildOverlayTraces(exp),
      {
        type: "scatter", mode: "markers",
        x: [expMin.epoch_h], y: [expMin.value],
        marker: { size: 8, color: tone().blue, line: { color: "#ffffff", width: 1.2 } },
        showlegend: false, hoverinfo: "skip",
      },
    ];
    expEl.querySelectorAll(".placeholder").forEach((n) => n.remove());
    Plotly.react(expEl, expTraces, expLayout, plotCfg);
    expEl.classList.remove("rolling-loading");

    // 2) 可叠帧数
    const frEl = $("frame-chart");
    const frMax = data.frame_count_max || { epoch_h: xVals[0], value: Math.max.apply(null, frames.filter(validNum).map(Number)) };
    const frVals = frames.filter(validNum).map(Number);
    const frYMin = Math.min.apply(null, frVals.concat([frMax.value]));
    const frYMax = Math.max.apply(null, frVals.concat([frMax.value]));
    const frAnn = extremeAnnotation(frMax, xVals, `${Math.round(Number(frMax.value))} 帧 @${fmt(frMax.epoch_h, 1)} h`, tone().red);
    const frLayout = rollingLayout(xVals, frYMin, frYMax, frAnn, false);
    const frTraces = [
      {
        type: "scatter", mode: "lines",
        x: x, y: frames,
        line: { color: tone().red, width: 3, shape: "linear" },
        name: "可叠帧数", showlegend: false,
        hovertemplate: "观测起始历元 %{x:.2f} h<br>可叠帧数 %{y:.0f} 帧<extra></extra>",
      },
      ...buildOverlayTraces(frames),
      {
        type: "scatter", mode: "markers",
        x: [frMax.epoch_h], y: [frMax.value],
        marker: { size: 8, color: tone().red, line: { color: "#ffffff", width: 1.2 } },
        showlegend: false, hoverinfo: "skip",
      },
    ];
    frEl.querySelectorAll(".placeholder").forEach((n) => n.remove());
    Plotly.react(frEl, frTraces, frLayout, plotCfg);
    frEl.classList.remove("rolling-loading");
  }

  // ---------- 数值摘要 ----------
  function renderSummary(target) {
    const nameEl = $("summary-name");
    const el = $("summary-content");
    nameEl.textContent = `#${target.index} ${target.name}`;
    if (!target || target.status === "error") {
      el.innerHTML = `<div class="error">该候选目标计算失败：${esc(target && target.error || "未知错误")}</div>`;
      return;
    }
    const s = target.summary || {};
    const b = s.brightest || {};
    const d = s.deepest || {};
    const excluded = Number(s.n_epochs_excluded || 0);
    const epochText = excluded > 0
      ? `${esc(s.n_epochs)} 个有效历元（排除 ${excluded}）`
      : `${esc(s.n_epochs)} 个历元`;
    const expanded = el.querySelector("details")?.open;
    el.innerHTML = `
      <div class="metric-row">
        <div class="metric-card metric-blue">
          <div class="metric-head"><span class="metric-dot"></span>目标视星等</div>
          <div class="metric-value">${fmt(s.app_mag_min, 3)}<span class="metric-dash">–</span>${fmt(s.app_mag_max, 3)}<span class="metric-unit">mag</span></div>
        </div>
        <div class="metric-card metric-red">
          <div class="metric-head"><span class="metric-dot"></span>极限星等</div>
          <div class="metric-value">${fmt(s.m_lim_min, 3)}<span class="metric-dash">–</span>${fmt(s.m_lim_max, 3)}<span class="metric-unit">mag</span></div>
        </div>
      </div>
      <div class="summary-core-card">
        <div class="summary-core-title">
          <span>核心结果</span>
          <span class="summary-core-meta">${epochText} · ${fmt(s.epoch_first_h, 2)}–${fmt(s.epoch_last_h, 2)} h</span>
        </div>
        <div class="core-grid">
          <div class="core-item"><span>最深历元 m_lim 最大</span><b>${fmt(d.m_lim, 3)} mag</b></div>
          <div class="core-item"><span>最深历元时刻</span><b>${fmt(d.epoch_h, 2)} h</b></div>
          <div class="core-item"><span>最佳多帧 SNR</span><b>${fmt(d.best_snr, 2)}</b></div>
          <div class="core-item"><span>总帧数 / 单帧曝光</span><b>${esc(d.frame_count)} 帧 · ${fmt(d.exposure_s, 2)} s</b></div>
          <div class="core-item"><span>最亮历元 m_app 最小</span><b>${fmt(b.app_mag, 3)} mag</b></div>
          <div class="core-item"><span>最亮历元时刻</span><b>${fmt(b.epoch_h, 2)} h</b></div>
        </div>
      </div>
      <details class="state-details" ${expanded ? "open" : ""}>
        <summary>初始状态（地心 J2000）与观测窗口</summary>
        <div>初始位置 (km)<br><b>${fmtVec(target.initial_pos, 3)}</b></div>
        <div>初始速度 (km/s)<br><b>${fmtVec(target.initial_vel, 6)}</b></div>
        <div>最深历元可见时长 <b>${fmt(d.t_exit_s, 2)} s</b></div>
        ${d.frame_limited ? "<div>受最大帧数限制</div>" : ""}
      </details>`;
  }

  // ---------- 3D 轨道 ----------
  let earthMeshCache = null;
  function earthMesh() {
    if (earthMeshCache) return earthMeshCache;
    const R = 6371.0;
    // 49×81 经纬网格：提高分辨率，使昼夜分界线（晨昏线）更平滑
    const nLat = 49, nLon = 81;
    const x = [], y = [], z = [];
    for (let i = 0; i < nLat; i++) {
      const lat = -Math.PI / 2 + Math.PI * i / (nLat - 1);
      const rowX = [], rowY = [], rowZ = [];
      for (let j = 0; j < nLon; j++) {
        const lon = 2 * Math.PI * j / (nLon - 1);
        rowX.push(R * Math.cos(lat) * Math.cos(lon));
        rowY.push(R * Math.cos(lat) * Math.sin(lon));
        rowZ.push(R * Math.sin(lat));
      }
      x.push(rowX); y.push(rowY); z.push(rowZ);
    }
    earthMeshCache = { x, y, z };
    return earthMeshCache;
  }

  function render3DIfNeeded(data) {
    if (!data || !data.observer || !data.observer.orbit) return;
    const selector = $("orbit-frame");
    selector.disabled = !data.observer.mcemr;
    if (data.observer.frame_error) {
      selector.value = "J2000";
      selector.title = data.observer.frame_error;
    } else selector.title = "切换轨道坐标系（仅改变三维显示）";
    if (selector.value === "MCEMR" && selector.disabled) return;
    data = orbitSceneData(data, selector.value);
    scene.update(data,state.selectedId);
    if (!axesMode) return;
    const targets = (data.targets || []).filter((t) => t.status === "done" && t.orbit);
    const sig = JSON.stringify([
      data.frame, data.observer.utc_start, data.observer.n_samples,
      targets.map((t) => [t.index, t.name, t.orbit && t.orbit.x ? t.orbit.x.length : 0]),
      state.selectedId
    ]);
    if (sig === state.last3DSignature) return;
    state.last3DSignature = sig;

    const el = $("orbit-3d");
    if (!state.plotlyReady) {
      el.innerHTML = "";
      state.plotlyReady = true;
    }

    const earth = earthMesh();
    const traces = [];
    const sunDirRaw = data.observer.earth_sun_dir || data.observer.sun_dir;
    let sunDir = null;
    if (Array.isArray(sunDirRaw) && sunDirRaw.length === 3) {
      const sd = sunDirRaw.map(Number);
      const sn = Math.hypot(sd[0], sd[1], sd[2]);
      if (sn > 0 && Number.isFinite(sn)) sunDir = sd.map((v) => v / sn);
    }
    const ER = 6371.0;
    // 地表明暗完全由太阳方向决定：d = n·sunDir = cos(太阳天顶角)
    // d > 0 为受光面（昼半球，越正对太阳越亮）；d < 0 为背光面（夜半球，快速压暗并保持纯暗）
    // 不再使用任何太阳光箭头/射线/文字标注，仅靠地球本身的亮暗对比表达光照方向。
    const earthSurfaceColor = earth.x.map((row, i) => row.map((_, j) => {
      if (!sunDir) return -0.16; // 缺少太阳方向时用均匀暗蓝（避免默认按 z 坐标产生错误的“昼夜”）
      const nx = earth.x[i][j] / ER, ny = earth.y[i][j] / ER, nz = earth.z[i][j] / ER;
      const d = nx * sunDir[0] + ny * sunDir[1] + nz * sunDir[2];
      if (d >= 0) return Math.pow(d, 0.75);
      return -Math.min(1, -d * 5);
    }));
    const earthTrace = {
      type: "surface", x: earth.x, y: earth.y, z: earth.z,
      surfacecolor: earthSurfaceColor, cmin: -1, cmax: 1,
      // 色标 0~0.5 对应夜面（近黑），0.5 附近为晨昏线，0.5~1 对应昼面（深蓝→亮青白）
      colorscale: [
        [0.00, "#03070f"], [0.20, "#050c18"], [0.38, "#081627"], [0.48, "#0c2138"],
        [0.50, "#12314f"], [0.56, "#1a4a78"], [0.68, "#2a79c0"], [0.82, "#58b9f0"],
        [0.93, "#9bdfff"], [1.00, "#d7f4ff"],
      ],
      opacity: 1.0, showscale: false, hoverinfo: "skip",
      // ambient=1 且 diffuse/specular/fresnel=0：颜色完全由 sunDir 明暗映射控制，避免 Plotly 相机光照冲淡夜面
      lighting: { ambient: 1.0, diffuse: 0.0, specular: 0.0, fresnel: 0.0, roughness: 1.0 },
      name: "地球", showlegend: false,
    };
    if (data.frame === "MCEMR") {
      const ex = data.observer.earth_x;
      const scaled = rows => rows.map(row => row.map(value => value * 1737.4 / ER));
      const light = data.observer.sun_dir;
      const lunarShade = earth.x.map((row,i) => row.map((x,j) =>
        (x*light[0]+earth.y[i][j]*light[1]+earth.z[i][j]*light[2])/ER));
      traces.push({...earthTrace, name:"月球", x:scaled(earth.x), y:scaled(earth.y),
        z:scaled(earth.z), surfacecolor:lunarShade,
        colorscale:[[0,"#252e42"],[.49,"#515b6b"],[.56,"#a6acb5"],[1,"#f0efea"]]});
      if (data.showEarth) {
        traces.push({...earthTrace, x:earth.x.map(row=>row.map(x=>x+ex))});
      }
      const labels = data.showEarth ? ["月球","地球（弧段中点）"] : ["月球"];
      traces.push({type:"scatter3d", mode:"text", text:labels, textposition:"top center",
        textfont:{size:11,color:"#cfddf1"}, x:data.showEarth?[0,ex]:[0],
        y:labels.map(()=>0),z:data.showEarth?[6400,10500]:[2100],hoverinfo:"skip",showlegend:false});
    } else traces.push(earthTrace);

    const obs = data.observer.orbit;
    traces.push({
      type: "scatter3d", mode: "lines", x: obs.x, y: obs.y, z: obs.z,
      line: { color: "#4edaff", width: 5.5 },
      name: "观测卫星轨道", hovertemplate: "观测卫星轨道<extra></extra>",
      showlegend: true,
    });
    const obsR0 = data.observer.initial_pos || [obs.x[0], obs.y[0], obs.z[0]];
    traces.push({
      type: "scatter3d", mode: "markers", x: [obsR0[0]], y: [obsR0[1]], z: [obsR0[2]],
      marker: { size: 4.5, color: "#4edaff" }, name: "观测卫星起点",
      hovertemplate: "观测卫星起点<extra></extra>", showlegend: false,
    });

    const unselected = targets.filter((t) => t.index !== state.selectedId);
    const selected = targets.filter((t) => t.index === state.selectedId);
    unselected.forEach((t) => {
      const o = t.orbit;
      traces.push({
        type: "scatter3d", mode: "lines", x: o.x, y: o.y, z: o.z,
        line: { color: "#94a3b8", width: 1.7 }, opacity: 0.55,
        name: t.name, hovertemplate: `${esc(t.name)}<extra></extra>`,
        showlegend: false,
      });
    });
    selected.forEach((t) => {
      const o = t.orbit;
      traces.push({
        type: "scatter3d", mode: "lines", x: o.x, y: o.y, z: o.z,
        line: { color: "#ffb069", width: 6.3 }, opacity: 1.0,
        name: `当前目标：${t.name}`, hovertemplate: `当前目标：${esc(t.name)}<extra></extra>`,
        showlegend: true,
      });
      const r0 = t.initial_pos || [o.x[0], o.y[0], o.z[0]];
      traces.push({
        type: "scatter3d", mode: "markers", x: [r0[0]], y: [r0[1]], z: [r0[2]],
        marker: { size: 6, color: "#ffb069", line: { color: "#fff", width: 1 } },
        name: "当前目标起点", showlegend: false,
        hovertemplate: `当前目标起点：${esc(t.name)}<extra></extra>`,
      });
    });

    const axis = (title) => ({
      title: { text: title, font: {size:12,color:"#ccdff9"} },
      gridcolor:"#243d60", zerolinecolor:"#455b7b", showbackground:false,
      tickfont:{size:11,color:"#a6bddb"}, nticks:5,
    });
    // 默认相机视线尽量垂直于太阳方向，使地球上呈现“半明半暗”的昼夜分界；
    // 相机略偏向太阳一侧（eye·sunDir≈0.25），亮面可见更多，同时保留清晰的晨昏线。
    const defaultEye = (() => {
      const base = { x: 1.58, y: 1.58, z: 0.9 };
      if (data.frame === "MCEMR") return {x:0.45,y:-1.65,z:1.05};
      if (!sunDir) return base;
      const dist = Math.hypot(base.x, base.y, base.z);
      let hx = sunDir[1], hy = -sunDir[0], hz = 0;
      const hn = Math.hypot(hx, hy, hz);
      if (hn < 1e-6) { hx = 1; hy = 0; hz = 0; } else { hx /= hn; hy /= hn; hz /= hn; }
      // 固定选取与默认相机同侧的水平方向，避免相机方向随机翻转
      if (hx * base.x + hy * base.y < 0) { hx = -hx; hy = -hy; }
      const along = 0.25;
      const side = Math.sqrt(1 - along * along);
      return {
        x: (hx * side + sunDir[0] * along) * dist,
        y: (hy * side + sunDir[1] * along) * dist,
        z: (hz * side + sunDir[2] * along) * dist + 0.35,
      };
    })();
    const layout = {
      margin: { l: 4, r: 4, t: 4, b: 4 },
      paper_bgcolor: "#081529", plot_bgcolor: "#081529",
      showlegend: false,
      scene: {
        bgcolor: "#081529",
        domain: { x: [0.02, 0.98], y: [0.05, 0.99] },
        xaxis: axis("X 轴 [km]"), yaxis: axis("Y 轴 [km]"), zaxis: axis("Z 轴 [km]"),
        aspectmode: "data",
        camera: { eye: defaultEye, projection: {type:"orthographic"} },
      },
      uirevision: "orbit3d-"+data.frame,
    };
    const config = { responsive:true, displaylogo:false, scrollZoom:true };
    Plotly.react(el,traces,layout,config).catch(()=>{
      setAxes(false);
      $("view-hint").textContent = "当前浏览器无法使用 WebGL，已切换到轨道视图";
    });
  }

  function setAxes(value) {
    axesMode = value;
    $("orbit-3d").classList.toggle("hidden",!value);
    $("scene").hidden=value;
    $("scene-button").setAttribute("aria-pressed",String(!value));
    $("axes-button").setAttribute("aria-pressed",String(value));
    if (value) {
      state.last3DSignature="";
      render3DIfNeeded(state.job);
      if (state.plotlyReady) Plotly.Plots.resize($("orbit-3d"));
    }
  }

  // ---------- 文件上传卡片 ----------
  function formatFileSize(bytes) {
    if (!Number.isFinite(bytes)) return "";
    if (bytes < 1024) return bytes + " B";
    if (bytes < 1024 * 1024) return (bytes / 1024).toFixed(1) + " KB";
    return (bytes / (1024 * 1024)).toFixed(1) + " MB";
  }
  function syncFileDrop(input) {
    if (!input) return;
    const drop = input.closest(".file-drop");
    if (!drop) return;
    const nameEl = drop.querySelector(".file-name");
    const metaEl = drop.querySelector(".file-meta");

    const file = input.files && input.files[0];
    if (file) {
      nameEl.textContent = file.name;
      metaEl.textContent = "已选择 · " + formatFileSize(file.size);

      drop.classList.add("has-file");
    } else {
      nameEl.textContent = "选择文件或拖入此处";
      metaEl.textContent = metaEl.dataset.empty || "";

      drop.classList.remove("has-file");
    }
  }
  function bindFileDrop(input) {
    if (!input) return;
    const drop = input.closest(".file-drop");
    input.addEventListener("change", () => syncFileDrop(input));
    if (!drop) return;
    ["dragenter", "dragover"].forEach((ev) => {
      drop.addEventListener(ev, (e) => {
        e.preventDefault(); e.stopPropagation();
        drop.classList.add("dragover");
      });
    });
    ["dragleave", "dragend"].forEach((ev) => {
      drop.addEventListener(ev, (e) => {
        e.preventDefault(); e.stopPropagation();
        drop.classList.remove("dragover");
      });
    });
    drop.addEventListener("drop", (e) => {
      e.preventDefault(); e.stopPropagation();
      drop.classList.remove("dragover");
      const files = e.dataTransfer && e.dataTransfer.files;
      if (files && files.length) {
        try {
          const dt = new DataTransfer();
          dt.items.add(files[0]);
          input.files = dt.files;
          input.dispatchEvent(new Event("change", { bubbles: true }));
        } catch (err) { /* 忽略不支持 DataTransfer 的浏览器 */ }
      }
    });
  }

  // ---------- 事件绑定 ----------
  function bindEvents() {
    const form = $("job-form");
    bindFileDrop($("observer-csv"));
    bindFileDrop($("target-csv"));
    form.addEventListener("submit", (e) => {
      e.preventDefault();
      showFormError("");
      const obs = $("observer-csv").files;
      const tgt = $("target-csv").files;
      if (!obs || !obs.length) { showFormError("请选择观测轨道 CSV。"); return; }
      if (!tgt || !tgt.length) { showFormError("请选择目标轨道序列 CSV。"); return; }
      const fd = new FormData(form);
      startJobRequest("/api/jobs", { method: "POST", body: fd });
    });

    $("btn-sample").addEventListener("click", () => {
      for (const field of form.querySelectorAll("input[type=number]")) {
        if (!field.reportValidity()) return;
      }
      const fd = new FormData(form);
      for (const file of form.querySelectorAll('input[type="file"]')) fd.delete(file.name);
      startJobRequest("/api/sample", { method: "POST", body: fd });
    });

    $("btn-reset").addEventListener("click", () => {
      form.reset();
      // form.reset 会恢复默认数值；重新设置光度默认值
      form.elements["arhou"].value = "0.7853981633974483";
      form.elements["aspec"].value = "0.2";
      form.elements["adiff"].value = "0.8";
      form.elements["epoch_step"].value = "60";
      form.elements["window_s"].value = "300";
      form.elements["max_frames"].value = "";
      form.elements["sun_avoid_deg"].value = "0";
      form.elements["earth_avoid_deg"].value = "0";
      form.elements["moon_avoid_deg"].value = "0";
      form.elements["aperture_m"].value = "0.166";
      form.elements["f_number"].value = "4.518";
      form.elements["pixel_scale_arcsec"].value = "2.7502";
      form.elements["psf_fwhm_arcsec"].value = "5.5";
      form.elements["jitter_arcsec"].value = "0.2";
      form.elements["read_noise_e"].value = "4.1";
      form.elements["dark_current_e"].value = "0.03";
      form.elements["quantum_efficiency"].value = "0.71";
      form.elements["throughput"].value = "0.70";
      syncFileDrop($("observer-csv"));
      syncFileDrop($("target-csv"));
      resetUI();
      setRunDisabled(false);
      showPreview();
    });

    $("target-list").addEventListener("click", (e) => {
      const item = e.target.closest(".target-item");
      if (!item || item.classList.contains("error")) return;
      const idx = Number(item.dataset.index);
      const done = doneTargets();
      const pos = done.findIndex((t) => t.index === idx);
      if (pos >= 0) selectByPos(pos, true);
    });

    $("btn-prev").addEventListener("click", () => stepSelection(-1));
    $("btn-next").addEventListener("click", () => stepSelection(1));
    $("btn-play").addEventListener("click", () => {
      state.playing = !state.playing;
      updatePlayButton();
      schedulePlay();
    });
    $("play-speed").addEventListener("change", (e) => {
      state.playSpeed = Number(e.target.value) || 4000;
      schedulePlay();
    });

    const modal = $("help-modal");
    $("btn-help").onclick = () => modal.showModal();
    $("help-close").onclick = () => modal.close();
    modal.onclick = (e) => {if (e.target === modal) modal.close();};
    $("theme").onclick = () => {
      document.documentElement.dataset.theme = dark() ? "light" : "dark";
      form.elements.theme.defaultValue = document.documentElement.dataset.theme;
      if (!browserMode) history.replaceState(null,"",dark()?"/v2":"/");
      state.rollingKey=null;
      renderSelection();
    };
    $("target-list").onkeydown = e => {
      if(e.key==="Enter"||e.key===" "){e.preventDefault();e.target.click();}
    };
    $("orbit-frame").onchange = () => {
      state.last3DSignature = "";
      render3DIfNeeded(state.job);
    };
    $("scene-button").onclick = () => setAxes(false);
    $("axes-button").onclick = () => {
      if (!state.job?.observer?.orbit) return;
      if (!document.createElement("canvas").getContext("webgl")) {
        $("view-hint").textContent="浏览器未启用 WebGL，当前使用轨道视图";
        return;
      }
      setAxes(true);
    };
    $("reset-view").onclick = () => {
      if (!axesMode) return scene.reset();
      Plotly.purge($("orbit-3d")); state.plotlyReady=false;
      setAxes(true);
    };
    $("expand").onclick=()=>{
      const on=$("orbit-panel").classList.toggle("expanded");
      $("expand").title=on?"还原视图（Esc）":"放大轨道视图";
      $("expand").setAttribute("aria-label",$("expand").title);
      if (axesMode) Plotly.Plots.resize($("orbit-3d"));
    };
    document.addEventListener("keydown",e=>{
      if (e.key==="Escape" && $("orbit-panel").classList.contains("expanded")) $("expand").click();
    });
    form.addEventListener("invalid",e=>{
      const fold=e.target.closest("details");
      if(fold) fold.open=true;
    },true);
  }

  window.addEventListener("DOMContentLoaded", () => {
    bindEvents();
    updatePlayButton();
    updateControls();
    showPreview();
  });
})();
