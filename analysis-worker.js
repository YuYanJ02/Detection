"use strict";
// A fresh, in-memory filesystem per run. Never send user files to the network.
const base = "https://cdn.jsdelivr.net/pyodide/v0.27.7/full/";
const sources = [
  "webapp/__init__.py", "webapp/engine.py", "webapp/mcemr.py", "webapp/browser.py", "webapp/backend_core.py",
  "custom_geometry_analysis.py", "orbit_propagation.py", "target_brightness.py",
  "code_py/photometry.py", "code_py/sensor_config.py", "code_py/observation_atlas_config.py",
  "code_py/observation_model.py", "code_py/orbit_fourier_validation.py", "code_py/zodiacal_background.py",
  "application/model.py"
];
async function getFile(path) {
  const r = await fetch(path + self.location.search);
  if (!r.ok) throw new Error(path + " 加载失败 (" + r.status + ")");
  return new Uint8Array(await r.arrayBuffer());
}
function report(progress, stage) {
  postMessage({...(progress != null ? {progress} : {}), ...(stage ? {stage} : {})});
}
self.onmessage = async ({data: {sample, form}}) => {
  let step = "加载 Python";
  try {
    importScripts(base + "pyodide.js");
    const py = await loadPyodide({indexURL: base});
    report(0, "正在加载 NumPy、SciPy、pandas 与 Astropy，首次运行可能需要几分钟…");
    const {observer_csv, target_csv, ...params} = form;
    step = "载入计算依赖与输入文件";
    const fs = py.FS;
    const root = "/detection/";
    for (const dir of ["webapp", "code_py", "application"]) fs.mkdirTree(root + dir);
    await Promise.all([
      py.loadPackage(["numpy","scipy","pandas","astropy"]),
      ...sources.map(async p => fs.writeFile(root + p, await getFile(p))),
      ...[[observer_csv, "observer.csv", "webapp/synthetic_observer.csv"],
          [target_csv, "targets.csv", "webapp/synthetic_targets.csv"]].map(async ([file, name, path]) => {
        const bytes = sample ? await getFile(path) : new Uint8Array(await file.arrayBuffer());
        if (!bytes.length) throw new Error("请选择非空的 CSV 文件");
        fs.writeFile(root + name, bytes);
      })
    ]);
    report(0, "正在初始化观测分析模型…");
    step = "初始化分析模型";
    py.runPython("import sys\nsys.path.insert(0, '/detection')\nfrom webapp.browser import run");
    step = "分析轨道";
    py.globals.set("parameters", JSON.stringify(params));
    py.globals.set("report", report);
    const result = py.runPython("run(parameters, report)");
    postMessage(JSON.parse(result));
  } catch (e) {
    const msg = String(e.message || (e.errno ? "文件系统错误 " + e.errno : e)).trim().split("\n").pop();
    postMessage({status:"error", error:step + "失败 · " + msg + "。请检查输入与网络，或使用仓库中的本机版。"});
  }
};
