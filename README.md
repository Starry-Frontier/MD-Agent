# MD-Agent

MD-Agent 在 Windows 上通过本地 Ollama 调用 Qwen3.5-9B，由 WSL Ubuntu 中的 GROMACS 检查已有轨迹并计算蛋白 Cα RMSD。模型选择工具，Python 检查项目 ID、授权、文件和采样参数。计算在本地执行。

## 快速开始

需要 Python 3.9 或更高版本、Windows 版 Ollama、已下载的 `qwen3.5:9b-q4_K_M` 模型和 WSL Ubuntu 中可用的 GROMACS。实测环境使用 Python 3.12。在源码根目录的 PowerShell 中运行以下命令。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\md-agent-demo.exe --gmx gmx
```

[公开示例与安装验收](PUBLIC_EXAMPLE.md) 说明了环境检查、wheel 离线安装和故障测试。示例生成 11 帧合成坐标，检查实际工具调用，并逐点比较 6 个 RMSD 值与解析结果。它只用于数值验收。

## 使用自己的轨迹

在本地工作目录创建 `project.json`，将相对路径替换成实际输入。文件必须位于工作区内。

```json
{
  "project_id": "example",
  "trajectory": "inputs/trajectory.xtc",
  "tpr": "inputs/reference.tpr"
}
```

```powershell
$task = '先核验轨迹，再计算蛋白 Cα RMSD，每 20 ps 取一帧，报告总帧数和采样帧数。'
.\.venv\Scripts\md-agent.exe --config .\project.json --workspace . --gmx gmx --allow-rmsd --require-result rmsd --task $task
```

- `inspect_trajectory` 检查 XTC/TRR 的原子数、帧数、保存间隔与 TPR 的匹配情况。若轨迹只包含部分原子，请同时提供生成该轨迹时使用的 `trajectory_index` 和 `trajectory_group`，组内原子须按原拓扑顺序排列。可用 `trajectory_sha256`、`tpr_sha256` 和 `trajectory_index_sha256` 固定输入。
- `calculate_ca_rmsd` 使用 TPR 参考坐标，在 Cα 组上完成旋转、平移拟合与非质量加权 RMSD 计算。当前支持时间严格递增且保存间隔固定的轨迹，采样间隔须为保存间隔的整数倍。采样从原始首帧开始，至少要有两个采样点。程序核对实际选组、采样点总数和每个时间戳。仅核验输入时，省略 `--allow-rmsd` 和 `--require-result rmsd` 并修改任务描述。
- 安装后的命令默认使用当前目录，`--workspace` 可指定工作区。用 `--gmx` 指定 WSL 内的可执行文件路径，`--models` 指定已下载的模型目录。结果写入 `outputs/md_agent/<run_id>/`，`ca_rmsd.csv` 和 `ca_rmsd.xvg` 使用 ps 和 nm。请将记录原始任务、配置、路径和工具参数的 `run.json` 保留在本地。

## MM/GBSA 支持范围

公开版提供轨迹核验和 Cα RMSD。MM/GBSA 与逐残基能量分解接口只供安装了专用适配器的本地工作区使用，依赖固定的预处理轨迹、Amber 拓扑、帧映射、计算脚本及同帧历史结果。公开源码和 wheel 均不含适配器、真实体系配置或研究数据。缺少适配器时，程序会在启动模型之前拒绝 MM/GBSA 配置。

当前不支持任意新体系的 MM/GBSA、从 XTC/TPR 自动生成 Amber 输入、MM/PBSA 或熵校正。RMSD 只能反映相对于参考结构的位移，不能据此推算结合自由能或解离常数。

## 持续集成与安全

[GitHub Actions 工作流](.github/workflows/ci.yml) 检查发布文件、凭据、wheel、命令行入口和离线测试。Linux 另用真实 GROMACS 检查合成几何。完整的 Windows、WSL 和本地模型验收请运行 `md-agent-demo`。向公开仓库提交文件前请阅读[安全说明](SECURITY.md)。

## 许可证

本仓库分发的原创代码、文档和合成示例采用 [MIT 许可证](LICENSE)。外部软件、模型权重和用户数据由各自的许可或授权条款管理，未打包分发。
