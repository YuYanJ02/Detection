# Detection · 多潜在目标观测分析

[打开在线工作台](https://yuyanj02.github.io/Detection/) · [观测轨道示例](webapp/synthetic_observer.csv) · [目标初值示例](webapp/synthetic_targets.csv)

在地心 J2000 坐标系下，从一条观测者轨道和多组候选目标初始状态出发，比较目标的视星等、极限星等、曝光时间和帧数。可旋转三维轨道、切换目标、调整相机和光度参数，并下载逐历元结果。

## 在线使用

1. 打开网页即可查看 **24 h 模拟预览**。选择不同的目标，查看轨道高亮和对应的曲线。预览由四个模拟目标计算得到，扫描间隔为 300 s。
2. 点击 **运行 1 h 示例**，用当前配置重新计算一小时模拟轨道。默认每 60 s 扫描一次。首次运行要从 CDN 加载 Python 科学计算库，请保持页面打开。
3. 使用自己的输入时，分别选择两个 CSV，点击 **开始计算**。目标名称可以重复，但使用不同的名字更便于对照。选择目标后，点击 **逐历元 CSV** 保存结果。重置或刷新会清除浏览器中的任务。
4. 长时间序列、大文件、批量目标或需要 PNG 原图时，建议运行下方的本机版。

公开网页通过 GitHub Pages 提供静态文件。Plotly 从 cdn.plot.ly 加载，Pyodide 及科学计算包从 jsDelivr 加载。计算使用浏览器的 Web Worker，应用不将所选 CSV 发送到服务器。处理敏感数据时，建议在本机安装依赖后离线运行。演示数据由 [generate_demo.py](generate_demo.py) 从解析圆轨道生成，仅用于演示，不代表实际观测。

## 切换三维轨道坐标系

点击「三维轨道」旁的 **地心 J2000**，选择 **月心 MCEMR**。普通轨道和坐标轴视图共用同一组选项，切换时自动重新取景。输入文件、初始状态摘要和观测分析仍使用地心 J2000。

MCEMR 采用项目 STK 场景中的轴向约定。月心为原点，−X 指向地球，−Z 沿月球轨道角动量方向，Y 轴按右手系确定。程序优先采用 CSV 中的月球位置，缺失时使用内置星历。旋转轴由月球位置及其时间样条的导数确定，观测卫星与候选目标按各自的绘图时刻逐点变换，距离单位为 km。

地球球体与日照方向取弧段中点附近的采样时刻，地月距离随时间略有变化。若全部轨道都在月球一侧，视图会省略远处的地球以便看清局部轨道。若输入了全零或静止的月球位置，请修正或移除这些列后重新计算。

## 输入约定

两个文件都使用地心 J2000，位置单位为 km，速度单位为 km/s。建议使用 UTF-8 编码，逗号分隔，小数点使用英文句点。

**观测者轨道**按时间递增，每行一个采样点，推荐以下表头。

```csv
utc,observer_x,observer_y,observer_z,observer_vx,observer_vy,observer_vz
```

- UTC 采用 ISO 8601，例如 `2024-01-01T00:00:00Z`。也支持儒略日和 Unix 时间戳。建议提供足够密集的采样，弧段长度应大于扫描窗口。
- 可以附加 `sun_x,sun_y,sun_z,moon_x,moon_y,moon_z` 列。缺失的日月星历由 Astropy 内置星历补充。

**目标轨道序列**每行提供一个目标在观测首历元的初始状态。可选名称列为 `name`。

```csv
name,x,y,z,vx,vy,vz
```

传播时长跟随观测弧段。分析使用轨道数值积分、光度模型和传感器参数估计曝光表现。极限星等使用信噪比阈值 7.68。启用天体规避角后，应结合 CSV 中的 `geometry_valid`、`sun_ok`、`earth_ok` 和 `moon_ok` 判断历元是否有效。模拟结果受输入精度、模型和参数影响。

## 在本机运行 Flask

建议使用 Python 3.11 或 3.12。进入仓库根目录后，在 Windows PowerShell 运行以下命令。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -X utf8 webapp/app.py --host 127.0.0.1 --port 5055
```

macOS 或 Linux 可使用以下命令。

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python webapp/app.py --host 127.0.0.1 --port 5055
```

打开 [深色工作台](http://127.0.0.1:5055/v2) 或 [浅色工作台](http://127.0.0.1:5055/)。本机版使用 Python 包自带的 Plotly，并在 `webapp/jobs/` 保存输入、逐历元 CSV、摘要和 PNG。任务文件会保留在磁盘上，由使用者按需清理。开发服务器适合个人本机使用，请勿直接暴露到公网。

## 维护与测试

- `webapp/engine.py`、`webapp/backend_core.py` 供 Flask 和浏览器共用。浏览器通过 `analysis-worker.js` 和 `webapp/browser.py` 调用，直接绘制交互曲线。本机版会额外生成 PNG。
- 在安装依赖的环境中运行 `python test_detection.py`，核对四个模拟目标在两个 Python 入口的摘要、曲线及 CSV，并检查 Flask 的 PNG 和输入校验。此测试不覆盖浏览器网络加载。
- 修改演示轨道时运行 `python generate_demo.py`。修改模板后运行 `python build_site.py`，将深色模板重新生成为根目录的 `index.html`。使用 `python -m http.server 8080 --bind 127.0.0.1` 可在本机预览静态入口。
- [GitHub Pages 设置](https://github.com/YuYanJ02/Detection/settings/pages) 选择 **Deploy from a branch → main → /(root)**。发布时只提交源码和合成示例，勿提交个人输入、历史任务或本机环境。
