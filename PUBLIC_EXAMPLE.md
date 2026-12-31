# MD-Agent 公开示例与安装验收

在 Windows 上用本地 Qwen3.5-9B 调用 WSL Ubuntu 中的 GROMACS，检查轨迹并计算 Cα RMSD。示例从数学公式生成 12 个标记为 ALA/CA 的点，不需要真实蛋白、外部力场、项目数据、AmberTools 或历史结果。合成轨迹只用于数值测试，不代表分子动力学模拟。

## 1. 准备运行环境

验收使用 Windows、Python 3.12、WSL2 Ubuntu、GROMACS 2026.4 和 Windows 版 Ollama。请使用本地磁盘上可写的目录，并保持 WSL 默认的 `/mnt/<盘符>` 挂载方式。先在 PowerShell 中检查环境。

```powershell
python --version
wsl.exe -d Ubuntu --exec gmx --version
ollama list
```

如果 WSL 中的 GROMACS 未加入 PATH，可在上面的版本检查和下方的 `--gmx` 参数中用实际 Linux 绝对路径替换 `gmx`。Windows 端需要能在 PATH 中找到 `ollama.exe`。模型标签为 `qwen3.5:9b-q4_K_M`。本地缺少模型时，可在已启动 Ollama 的环境中运行 `ollama pull qwen3.5:9b-q4_K_M`。安装包不含权重或 GROMACS。

## 2. 安装

在包含 `pyproject.toml` 的源码目录中执行以下命令。构建依赖为 `setuptools==80.9.0`，运行时只用 Python 标准库。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\python.exe -m pip check
```

如果已经取得预构建的 wheel，在包含该文件的空目录中使用以下离线安装步骤即可。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-index --no-deps .\md_agent_local-0.1.0a4-py3-none-any.whl
.\.venv\Scripts\python.exe -m pip check
```

## 3. 运行与判定

```powershell
.\.venv\Scripts\md-agent-demo.exe --gmx gmx
if ($LASTEXITCODE -ne 0) { throw 'MD-Agent 公开示例未通过' }
```

命令使用 `OLLAMA_MODELS` 指定的缓存，未设置时使用 `%USERPROFILE%\.ollama\models`。可通过 `--models` 指定其他已下载的模型目录。每次运行均新建 `public-demo/<id>/`，可用 `--output` 更改父目录。程序自行启动仅监听本机的 Ollama 服务并在结束时关闭该实例。

1. 生成器写入坐标、拓扑和参数，用 `gmx grompp` 和 `gmx trjconv` 生成 `inputs/reference.tpr`、`inputs/trajectory.xtc`。输入文件的 SHA-256 写入 `project.json`。
2. 已安装的 Agent 在 Python 隔离模式下接收中文任务。Qwen 必须依次调用 `inspect_trajectory` 和 `calculate_ca_rmsd`，后者的采样间隔必须是 20 ps。
3. 验收程序检查实际工具记录、输入哈希、帧数、时间轴和结果文件。只有退出码为 0 且 `acceptance.json` 中的 `status` 为 `passed` 才算通过。

| 检查项 | 预期值 |
|---|---|
| 参考与轨迹 | 12 个 Cα 点，0–100 ps 每 10 ps 一帧，共 11 帧 |
| 输出时间（ps） | 0、20、40、60、80、100 |
| RMSD（nm） | 0、0.02、0.04、0.06、0.08、0.10 |
| 误差 | CSV 与原始 XVG 数值一致，每点绝对误差及均值与 0.05 nm 的差均不超过 0.00001 nm |

每个点到中心的距离从 0.400 nm 开始，每帧增加 0.010 nm。整体的旋转和平移可通过拟合去掉。因此第 `i` 帧（从 0 开始）的理论 RMSD 为 `0.010 × i` nm。这个期望值独立于 GROMACS 的输出。

查看 `outputs/md_agent/<run_id>/run.json` 可核对调用顺序与参数，同目录的 `ca_rmsd.csv` 和 `ca_rmsd.xvg` 保存实测值。制备失败可检查 `inputs/grompp.log`、`inputs/trjconv.log`，模型调用失败可检查运行目录中的 `ollama.log`。请勿直接公开含有本地路径的原始日志。

源码包还包含 15 项反向测试。在安装了本版软件的虚拟环境和源码目录中运行以下命令，检查最近一次验收记录。复核会重新读取输入文件并计算摘要，逐项核对调用记录、运行版本、时间轴和数值统计。测试只修改临时副本。历史报告复核需保留原始输入、项目配置、运行记录及 CSV、XVG 文件。

```powershell
$case = Get-ChildItem -Directory .\public-demo | Sort-Object LastWriteTime -Descending | Select-Object -First 1
.\.venv\Scripts\python.exe -I .\tests\check_public_run.py $case.FullName
```

本例验收范围为安装、模型工具调用、轨迹核验和 RMSD。MM/GBSA 依赖独立的专用适配器和历史归档，均未随公开包分发。
