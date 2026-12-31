"""Local trajectory agent for GROMACS with an optional private MM/GBSA adapter."""

import argparse
import csv
import hashlib
from importlib.metadata import PackageNotFoundError, version as package_version
import json
import math
import os
import re
import shutil
import socket
import statistics
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import ProxyHandler, Request, build_opener
from uuid import uuid4


SOURCE = Path(__file__).resolve().parent


def runtime_settings():
    """Read an optional operator-installed pointer, never a path supplied by a project or model."""
    pointer = SOURCE / 'runtime.local.json'
    if not pointer.exists() and not pointer.is_symlink():
        return None, {}
    if not pointer.is_file() or pointer.is_symlink():
        raise ValueError('本地设置入口须为普通文件')
    record = json.loads(pointer.read_text(encoding='utf-8-sig'))
    relative = record.get('private_directory') if isinstance(record, dict) else None
    if not isinstance(relative, str) or not relative.strip():
        raise ValueError('本地设置需要非空 private_directory')
    directory = (SOURCE / relative).resolve(strict=True)
    if not directory.is_dir() or directory == SOURCE or SOURCE in directory.parents:
        raise ValueError('本地设置目录须位于源码目录外')
    path = directory / 'runtime.json'
    if not path.is_file() or path.is_symlink():
        raise ValueError('本地设置目录缺少有效的 runtime.json')
    settings = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(settings, dict) or 'workspace' not in settings:
        raise ValueError('本地设置缺少 workspace')
    for key in ('workspace', 'models', 'gmx'):
        if key in settings and (not isinstance(settings[key], str) or not settings[key].strip()
                                or '\0' in settings[key]):
            raise ValueError(f'本地设置 {key} 需要非空路径')
    if not (directory / settings['workspace']).is_dir():
        raise ValueError('本地设置 workspace 不是有效目录')
    return directory, settings


# Allow --help and diagnostics even if an optional installation has been moved.
SETTINGS_ERROR = None
try:
    PRIVATE, SETTINGS = runtime_settings()
    ROOT = (PRIVATE / SETTINGS['workspace']).resolve() if PRIVATE else Path.cwd()
except (OSError, RuntimeError, ValueError) as exc:
    PRIVATE, SETTINGS, ROOT = None, {}, Path.cwd()
    SETTINGS_ERROR = f'无法加载本地设置: {exc}'
MODEL = 'qwen3.5:9b-q4_K_M'
RESULT_TOOLS = {'rmsd': 'calculate_ca_rmsd', 'mmgbsa': 'calculate_mmgbsa'}
HTTP = build_opener(ProxyHandler({}))
SYSTEM = (
    '你是本地 MD-Agent，依据已配置的项目和已授权的工具工作。项目 ID 从上下文读取。'
    '要检查已有轨迹时调用 inspect_trajectory。需要计算 Cα RMSD 时先调用 inspect_trajectory，'
    '仅在检查通过后调用 calculate_ca_rmsd，stride_ps 使用用户指定的整数。每次只调用一个工具。'
    '工具失败时停止依赖该结果的操作。只报告工具实际返回的数值和文件名，分别标注轨迹总帧数和 RMSD 采样帧数。'
    'Cα RMSD 是结构偏移指标。不要由它推断结合自由能、Kd 或收敛。'
    '对于已配置的 MM/GBSA，先用 inspect_mmgbsa_inputs 核验指定帧和拓扑，然后用 calculate_mmgbsa'
    '重新计算 LCPO 总能和 ICOSA 逐残基分解。分别报告本次复算帧数、匹配帧误差和历史参照帧数。'
    'MM/GBSA 端点分数不可换算为可靠 Kd。'
)


def save_json(path, data):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def file_hash(path):
    sha256 = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            sha256.update(chunk)
    return sha256.hexdigest()


def local_adapter():
    path = PRIVATE / 'mmgbsa.local.json' if PRIVATE else None
    if not path or not path.is_file() or path.is_symlink():
        raise ValueError('未安装本地 MM/GBSA 专用适配器。公开包仅支持轨迹核验与 Cα RMSD。')
    adapter = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(adapter, dict) or not all(isinstance(adapter.get(k), str) and adapter[k]
                                               for k in ('profile', 'worker', 'amber_python')):
        raise ValueError('本地 MM/GBSA 适配器配置无效')
    worker = PRIVATE / adapter['worker']
    if (not re.fullmatch(r'[A-Za-z0-9_]+_worker\.py', adapter['worker']) or not worker.is_file()
            or worker.is_symlink() or not adapter['amber_python'].startswith('/')):
        raise ValueError('本地 MM/GBSA 适配器路径无效')
    return adapter


def load_project(config_path, root=ROOT):
    if SETTINGS_ERROR:
        raise ValueError(SETTINGS_ERROR)
    # Keep previous source CLI invocations valid after relocating local case files.
    if (PRIVATE and not config_path.exists() and config_path.parent.resolve() == SOURCE
            and config_path.suffix.lower() == '.json' and not config_path.name.endswith('.local.json')):
        config_path = PRIVATE / config_path.name
    config = json.loads(config_path.read_text(encoding='utf-8-sig'))
    if not isinstance(config, dict) or not isinstance(config.get('project_id'), str) or not config['project_id'].strip():
        raise ValueError('配置需要非空 project_id')
    endpoint = config.get('mmgbsa')
    if endpoint is not None and (not isinstance(endpoint, dict) or endpoint.get('profile') != local_adapter()['profile']
                                 or not isinstance(endpoint.get('frames'), list) or not 1 <= len(endpoint['frames']) <= 300):
        raise ValueError('配置需要有效的 MM/GBSA profile 及 1–300 个帧编号')
    if endpoint:
        seen = set()
        for frame in endpoint['frames']:
            if (not isinstance(frame, dict) or set(frame) != {'replica', 'selected_frame'}
                    or not isinstance(frame['replica'], str) or not frame['replica'].strip()
                    or type(frame['selected_frame']) is not int or frame['selected_frame'] < 1):
                raise ValueError('MM/GBSA 帧需要重复模拟编号和从 1 开始的整数帧号')
            identity = (frame['replica'], frame['selected_frame'])
            if identity in seen:
                raise ValueError('MM/GBSA 帧不能重复')
            seen.add(identity)
    for key in ('trajectory_index', 'trajectory_group'):
        if key in config and (not isinstance(config[key], str) or not config[key].strip()):
            raise ValueError(f'{key} 必须为非空字符串')
    if config.get('trajectory_index_sha256') is not None and not config.get('trajectory_index'):
        raise ValueError('配置了索引哈希但未提供 trajectory_index')
    if not config.get('trajectory') and not config.get('tpr') and endpoint:
        if any(key in config for key in ('trajectory', 'tpr', 'trajectory_group', 'trajectory_index',
                                         'trajectory_sha256', 'tpr_sha256')):
            raise ValueError('轨迹配置不完整，请提供有效的 trajectory 和 tpr')
        return config, {}
    if bool(config.get('trajectory_index')) != bool(config.get('trajectory_group')):
        raise ValueError('trajectory_index 和 trajectory_group 必须一起提供')
    files = {}
    for key, extensions in {'trajectory': ('.xtc', '.trr'), 'tpr': ('.tpr',),
                            'trajectory_index': ('.ndx',)}.items():
        if key == 'trajectory_index' and not config.get(key):
            continue
        if not isinstance(config.get(key), str) or not config[key].strip():
            raise ValueError(f'{key} 必须为非空文件路径')
        path = (root / config[key]).resolve(strict=True)
        path.relative_to(root)
        if not path.is_file() or path.suffix.lower() not in extensions or path.stat().st_size == 0:
            raise ValueError(f'{key} 文件不可用: {path}')
        sha = config.get(f'{key}_sha256')
        if sha is not None and (not isinstance(sha, str) or not re.fullmatch(r'[0-9a-fA-F]{64}', sha)):
            raise ValueError(f'{key}_sha256 必须为 64 位十六进制 SHA-256')
        files[key] = path
    group = config.get('trajectory_group')
    if group is not None and (not isinstance(group, str) or not re.fullmatch(r'[A-Za-z0-9_.+-]+', group)):
        raise ValueError('trajectory_group 必须是无空格的 GROMACS 索引组名')
    return config, files


def wsl_path(path):
    if not re.fullmatch(r'[a-zA-Z]:', path.drive) or not path.is_absolute():
        raise ValueError('WSL 路径需要 Windows 本地盘符和绝对路径')
    return f'/mnt/{path.drive[0].lower()}/{path.as_posix()[3:]}'


def gmx_command(directory, executable, *arguments):
    # Pass each argument directly to WSL. No user-supplied shell command is evaluated.
    return ['wsl.exe', '-d', 'Ubuntu', '--cd', wsl_path(directory), '--exec',
            executable or SETTINGS.get('gmx') or 'gmx', *arguments]


def default_models(root):
    if os.environ.get('OLLAMA_MODELS'):
        return Path(os.environ['OLLAMA_MODELS'])
    if PRIVATE and SETTINGS.get('models'):
        return (PRIVATE / SETTINGS['models']).resolve()
    return Path.home() / '.ollama' / 'models'


def index_atoms(path, name):
    groups = re.split(r'^\s*\[\s*([^\]\r\n]+?)\s*\]\s*$', path.read_text(encoding='utf-8-sig'), flags=re.M)
    blocks = [body for group, body in zip(groups[1::2], groups[2::2]) if group.strip() == name]
    if len(blocks) != 1:
        raise ValueError(f'索引文件须有且仅有一个 {name} 组')
    atoms = [int(value) for value in re.sub(r';[^\n]*', '', blocks[0]).split()]
    if not atoms or atoms[0] < 1 or any(a >= b for a, b in zip(atoms, atoms[1:])):
        raise ValueError('压缩轨迹的索引必须按原体系原子顺序递增且无重复')
    return atoms


class GromacsAnalysis:
    def __init__(self, config, files, output, state, root=ROOT, gmx=None):
        self.config, self.files, self.output, self.state = config, files, output, state
        self.root, self.gmx = root, gmx
        self.reference = files['tpr']
        self.fingerprints = {}
        self.inspection = None

    def run(self, label, *arguments, selections=''):
        command = gmx_command(self.output, self.gmx, *arguments)
        log = self.output / f'{label}.log'
        record = {'command': command, 'stdin': selections, 'log': log.name}
        self.state['gromacs_commands'].append(record)
        with log.open('wb') as stream:
            completed = subprocess.run(command, input=selections.encode('ascii'), stdout=stream,
                                       stderr=subprocess.STDOUT, cwd=str(self.output), timeout=600)
        record['exit_code'] = completed.returncode
        if completed.returncode:
            raise RuntimeError(f'GROMACS {label} 失败，退出码 {completed.returncode}，见 {log.name}')
        return log.read_text(encoding='utf-8', errors='replace')

    def inspect(self):
        if self.inspection is not None:
            return self.inspection
        version = self.run('gmx_version', '--version')
        match = re.search(r'^GROMACS version:\s*(\S+)', version, re.M)
        if not match:
            raise RuntimeError('未能验证 GROMACS 版本')
        source_files = {}
        for key, path in self.files.items():
            stat = path.stat()
            self.fingerprints[key] = (stat.st_size, stat.st_mtime_ns)
            source_files[key] = {'path': path.relative_to(self.root).as_posix(), 'bytes': stat.st_size,
                                 'sha256': file_hash(path)}
        self.state['source_files'] = source_files
        for key, source in source_files.items():
            pinned_hash = self.config.get(f'{key}_sha256')
            if pinned_hash and source['sha256'] != pinned_hash.lower():
                raise ValueError(f'{key} SHA-256 与配置不匹配')
        group = self.config.get('trajectory_group')
        if group:
            atoms = index_atoms(self.files['trajectory_index'], group)
            # Interactive GROMACS selections treat numeric names as group numbers.
            # Expose only the exact, validated list so no other group can be chosen.
            index = self.output / 'analysis_reference.ndx'
            with index.open('w', encoding='ascii') as stream:
                stream.write('[ ValidatedAtoms ]\n')
                for offset in range(0, len(atoms), 15):
                    stream.write(' '.join(map(str, atoms[offset:offset + 15])) + '\n')
            subset = self.output / 'analysis_reference.tpr'
            self.run('convert_tpr', 'convert-tpr', '-s', wsl_path(self.reference),
                     '-n', index.name, '-o', subset.name, selections='0\n')
            self.reference = subset
        counts = self.output / 'reference_atom_count.xvg'
        self.run('check_reference', 'select', '-s', wsl_path(self.reference), '-select', 'all',
                 '-os', counts.name, '-xvg', 'none')
        entries = counts.read_text(encoding='utf-8').split()
        if len(entries) != 2:
            raise ValueError('GROMACS 未确认参考拓扑的原子数')
        reference_count = float(entries[1])
        checked = self.run('check_trajectory', 'check', '-f', wsl_path(self.files['trajectory']))
        if re.search(r'^\s*(?:warning:\s*)?(?:incomplete frame|(?:corrupt(?:ed)?|truncated) (?:frame|trajectory))\b',
                     checked, re.I | re.M):
            raise ValueError('GROMACS 报告轨迹截断或损坏')
        atom_count = re.search(r'^# Atoms\s+(\d+)', checked, re.M)
        frames = re.search(r'^Coords[ \t]+(\d+)(?:[ \t]+(\S+))?', checked, re.M)
        first = re.search(r'Reading frame\s+0\s+time\s+(\S+)', checked)
        last = re.search(r'Last frame\s+(\d+)\s+time\s+(\S+)', checked)
        if not (atom_count and frames and first and last) or int(frames[1]) < 2 or not int(atom_count[1]):
            raise ValueError('GROMACS 未确认可分析的轨迹帧和时间范围')
        nframes = int(frames[1])
        start, end = float(first[1]), float(last[2])
        interval = float(frames[2]) if frames[2] else None
        if (re.search(r"Timesteps .*?(?:don't|do not) match", checked, re.I)
                or not all(map(math.isfinite, (start, end))) or end <= start
                or int(last[1]) + 1 != nframes or interval is None
                or not math.isfinite(interval) or interval <= 0
                or not math.isclose(end - start, interval * (nframes - 1), rel_tol=1e-5, abs_tol=0.001)):
            raise ValueError('坐标帧不完整或时间轴不是等间隔递增序列，见 check_trajectory.log')
        if reference_count != int(atom_count[1]):
            raise ValueError('轨迹与分析参考的原子数不匹配')
        if group and len(atoms) != int(atom_count[1]):
            raise ValueError('轨迹原子数与压缩输出索引组不匹配')
        self.verify_sources()
        self.inspection = {
            'ok': True, 'gromacs_version': match[1], 'atoms': int(atom_count[1]), 'frames': nframes,
            'first_time_ps': start, 'last_time_ps': end, 'frame_interval_ps': interval,
            'trajectory_group': group, 'reference_atoms': int(reference_count),
            'reference_sha256': file_hash(self.reference), 'check_log': 'check_trajectory.log',
        }
        return self.inspection

    def verify_sources(self):
        for key, (size, modified) in self.fingerprints.items():
            stat = self.files[key].stat()
            if (stat.st_size, stat.st_mtime_ns) != (size, modified):
                raise RuntimeError(f'分析期间输入发生变化: {key}')
        if self.inspection and self.fingerprints and file_hash(self.reference) != self.inspection['reference_sha256']:
            raise RuntimeError('分析参考拓扑在核验后发生变化')

    def rmsd(self, stride_ps):
        if self.inspection is None:
            raise ValueError('先完成轨迹核验，再运行 RMSD')
        if type(stride_ps) is not int or not 1 <= stride_ps <= 1000000:
            raise ValueError('stride_ps 必须为 1 至 1000000 的整数')
        frame_interval = self.inspection['frame_interval_ps']
        step = round(stride_ps / frame_interval)
        if step < 1 or not math.isclose(stride_ps, step * frame_interval, rel_tol=1e-6, abs_tol=1e-4):
            raise ValueError(f'采样间隔 {stride_ps} ps 必须是轨迹保存间隔 {frame_interval:g} ps 的整数倍')
        self.verify_sources()
        xvg = self.output / 'ca_rmsd.xvg'
        csv_path = self.output / 'ca_rmsd.csv'
        log = self.run('rmsd', 'rms', '-s', wsl_path(self.reference), '-f', wsl_path(self.files['trajectory']),
                       '-o', xvg.name, '-tu', 'ps', '-dt', str(stride_ps), '-fit', 'rot+trans', '-nomw',
                       '-pbc', '-xvg', 'none', selections='C-alpha\nC-alpha\n')
        ca_group = re.search(r'Group\s+(\d+)\s+\(\s*C-alpha\s*\)\s+has\s+(\d+) elements', log)
        selected = re.findall(r"Selected\s+(\d+):\s*'([^']+)'", log)
        pairs = [tuple(map(float, line.split())) for line in xvg.read_text(encoding='utf-8').splitlines()
                 if line.strip() and not line.startswith(('#', '@'))]
        if (len(pairs) < 2 or any(len(row) != 2 for row in pairs)
                or any(not math.isfinite(t) or not math.isfinite(v) or v < 0 for t, v in pairs)
                or any(t1 >= t2 for (t1, _), (t2, _) in zip(pairs, pairs[1:]))):
            raise ValueError('RMSD 输出的帧数、时间或数值未通过检查')
        if any(not math.isclose(t2 - t1, stride_ps, rel_tol=1e-6, abs_tol=0.001)
               for (t1, _), (t2, _) in zip(pairs, pairs[1:])):
            raise ValueError('RMSD 输出的实际采样间隔不符合请求，见 ca_rmsd.xvg')
        count = 1 + (self.inspection['frames'] - 1) // step
        start = self.inspection['first_time_ps']
        if len(pairs) != count or any(abs(t - (start + i * stride_ps)) > 0.001
                                      for i, (t, _) in enumerate(pairs)):
            raise ValueError('RMSD 输出存在缺帧或采样时间偏移，见 ca_rmsd.xvg')
        if (not ca_group or not 1 <= int(ca_group[2]) <= self.inspection['atoms']
                or selected != [(ca_group[1], 'C-alpha')] * 2):
            raise ValueError('未确认拟合和计算均使用 C-alpha 组，见 rmsd.log')
        self.verify_sources()
        with csv_path.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['time_ps', 'rmsd_nm'])
            writer.writerows(pairs)
        values = [v for _, v in pairs]
        return {'ok': True, 'series': csv_path.name, 'raw_series': xvg.name, 'frames': len(values),
                'first_time_ps': pairs[0][0], 'last_time_ps': pairs[-1][0], 'stride_ps': stride_ps,
                'mean_nm': statistics.mean(values), 'min_nm': min(values), 'max_nm': max(values),
                'last_nm': values[-1], 'fit_and_measure_group': 'C-alpha',
                'ca_atoms': int(ca_group[2]), 'reference': 'configured TPR coordinates',
                'mass_weighted': False, 'pbc_check': True}


class MMGBSAAnalysis:
    def __init__(self, config, output, state):
        self.adapter = local_adapter()
        if config.get('profile') != self.adapter['profile']:
            raise ValueError('MM/GBSA profile 与本地适配器不匹配')
        self.config, self.output, self.state = config, output, state
        self.inspected = False
        save_json(output / 'mmgbsa_request.json', config)

    def run(self, phase, result_name):
        command = ['wsl.exe', '-d', 'Ubuntu', '--cd', wsl_path(self.output), '--exec',
                   self.adapter['amber_python'], '-B',
                   wsl_path(PRIVATE / self.adapter['worker']), phase, wsl_path(self.output),
                   '--workspace', wsl_path(self.output.parents[2])]
        log = self.output / f'mmgbsa_{phase}.log'
        record = {'command': command, 'log': log.name}
        self.state.setdefault('ambertools_commands', []).append(record)
        save_json(self.output / 'run.json', self.state)
        timeout = 300 if phase == 'inspect' else 300 + 1800 * math.ceil(len(self.config['frames']) / 3)
        with log.open('wb') as stream:
            process = subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT,
                                       creationflags=subprocess.CREATE_NEW_PROCESS_GROUP)
            try:
                code = process.wait(timeout=timeout)
            except (KeyboardInterrupt, subprocess.TimeoutExpired):
                (self.output / 'mmgbsa.cancel').touch()
                try:
                    process.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    process.terminate()
                    process.wait(timeout=5)
                record['exit_code'] = process.returncode
                raise
        record['exit_code'] = code
        if code:
            raise RuntimeError(f'AmberTools {phase} 失败，退出码 {code}，见 {log.name}')
        output = json.loads((self.output / result_name).read_text(encoding='utf-8'))
        if output.get('ok') is not True:
            raise RuntimeError(f'未通过 MM/GBSA {phase} 核验，见 {result_name}')
        return output

    def inspect(self):
        result = self.run('inspect', 'mmgbsa_preflight.json')
        self.inspected = True
        return {'ok': True, 'selected_frame_count': len(result['selected_frames']),
                'selected_frames_preview': result['selected_frames'][:6], 'method': result['method'],
                'ambertools_version': result['ambertools_version'], 'file': 'mmgbsa_preflight.json'}

    def calculate(self):
        if not self.inspected:
            raise ValueError('先完成 MM/GBSA 输入核验，再运行端点分析')
        result = self.run('calculate', 'mmgbsa_comparison.json')
        return {k: v for k, v in result.items() if k not in ('matched_frames', 'top10_matched_receptor')}


def api(port, route, payload=None, timeout=180):
    data = None if payload is None else json.dumps(payload, ensure_ascii=False).encode('utf-8')
    request = Request(f'http://127.0.0.1:{port}/api/{route}', data=data,
                      headers={'Content-Type': 'application/json'})
    with HTTP.open(request, timeout=timeout) as response:
        result = json.load(response)
    if not isinstance(result, dict) or result.get('error'):
        raise RuntimeError(f'Ollama {route} 返回错误或无效响应')
    return result


def tool(name, description, **properties):
    return {'type': 'function', 'function': {'name': name, 'description': description,
            'parameters': {'type': 'object', 'properties': properties, 'required': list(properties),
                           'additionalProperties': False}}}


def conversation(port, args, config, output, analysis, endpoint, state):
    project_id = config['project_id']
    project = {'type': 'string', 'enum': [project_id]}
    tools = []
    if analysis is not None:
        tools.append(tool('inspect_trajectory', '用 GROMACS 检查已配置的轨迹、参考结构与原子分组。', project_id=project))
        if args.allow_rmsd:
            tools.append(tool('calculate_ca_rmsd', '检查通过后运行真实 GROMACS Cα RMSD。stride_ps 单位为 ps。',
                              project_id=project, stride_ps={'type': 'integer', 'minimum': 1, 'maximum': 1000000}))
    if endpoint is not None:
        tools.append(tool('inspect_mmgbsa_inputs', '核验所配置的 Amber 拓扑、归档轨迹、帧映射和历史比较数据。', project_id=project))
        if args.allow_mmgbsa:
            tools.append(tool('calculate_mmgbsa', '用 AmberTools 对已核验的选帧重新计算 MM/GBSA 总能和逐残基分解，并同帧比较。',
                              project_id=project))
    messages = [{'role': 'system', 'content': f'{SYSTEM}\n当前 project_id 为 {project_id}。'},
                {'role': 'user', 'content': args.task}]
    completed = set()
    for _ in range(5):
        response = api(port, 'chat', {'model': MODEL, 'tools': tools, 'messages': messages, 'stream': False,
                       'think': args.think, 'options': {'temperature': 0, 'seed': 42, 'num_ctx': 4096}})
        if not isinstance(response, dict) or not isinstance(response.get('message'), dict):
            raise RuntimeError('Ollama 未返回有效消息')
        if response.get('done') is False or response.get('done_reason') == 'length':
            raise RuntimeError('模型回复被截断，已停止执行')
        message = response['message']
        calls = message.get('tool_calls')
        if calls is None:
            calls = []
        if not isinstance(calls, list):
            raise ValueError('模型工具调用列表格式错误')
        if not calls:
            if not isinstance(message.get('content'), str) or not message['content'].strip():
                raise RuntimeError('模型未生成完整回复')
            required_tool = RESULT_TOOLS.get(args.require_result)
            if required_tool and required_tool not in completed:
                state['reply'] = message['content']
                raise RuntimeError(f'未执行要求的分析工具 {required_tool}')
            return message['content']
        if len(calls) != 1:
            raise ValueError('每轮只允许调用一个工具')
        item = calls[0].get('function') if isinstance(calls[0], dict) else None
        if not isinstance(item, dict) or not isinstance(item.get('name'), str):
            raise ValueError('模型工具调用格式错误')
        name, parameters = item['name'], item.get('arguments')
        record = {'name': name, 'arguments': parameters}
        state['tool_calls'].append(record)
        if name in completed or not isinstance(parameters, dict) or parameters.get('project_id') != project_id:
            raise ValueError(f'重复调用、参数格式错误或项目 ID 不匹配: {name}')
        prerequisite = {'calculate_ca_rmsd': 'inspect_trajectory',
                        'calculate_mmgbsa': 'inspect_mmgbsa_inputs'}.get(name)
        if prerequisite and prerequisite not in completed:
            raise ValueError(f'执行 {name} 前须成功完成 {prerequisite}')
        if name == 'inspect_trajectory' and analysis is not None and set(parameters) == {'project_id'}:
            result = analysis.inspect()
        elif name == 'calculate_ca_rmsd' and analysis is not None and args.allow_rmsd and set(parameters) == {'project_id', 'stride_ps'}:
            result = analysis.rmsd(parameters['stride_ps'])
        elif name == 'inspect_mmgbsa_inputs' and endpoint is not None and set(parameters) == {'project_id'}:
            result = endpoint.inspect()
        elif name == 'calculate_mmgbsa' and endpoint is not None and args.allow_mmgbsa and set(parameters) == {'project_id'}:
            result = endpoint.calculate()
        else:
            raise ValueError(f'工具未授权或参数不符合接口: {name}')
        record['result'] = result
        if not isinstance(result, dict) or result.get('ok') is not True:
            raise RuntimeError(f'工具未成功完成: {name}')
        completed.add(name)
        save_json(output / 'run.json', state)
        print(f'{name}: OK', flush=True)
        messages.append(message)
        messages.append({'role': 'tool', 'tool_name': name, 'content': json.dumps(result, ensure_ascii=False)})
    raise RuntimeError('工具调用达到轮数上限')


def stop_server(server, port, state):
    if server is None or server.poll() is not None:
        return
    try:
        if state.get('model_digest'):
            api(port, 'generate', {'model': MODEL, 'keep_alive': 0, 'stream': False}, timeout=10)
            state['model_unload_acknowledged'] = True
    except (OSError, ValueError, RuntimeError):
        state['model_unload_acknowledged'] = False
    finally:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()
            server.wait(timeout=5)


def run_agent(args):
    root = args.workspace.resolve(strict=True)
    if not root.is_dir() or not args.task.strip():
        raise ValueError('请指定有效的工作目录和非空任务')
    config, files = load_project(args.config, root)
    if args.allow_mmgbsa and not config.get('mmgbsa'):
        raise ValueError('授权 MM/GBSA 时必须配置 mmgbsa profile')
    if args.require_result == 'rmsd' and (not args.allow_rmsd or not files):
        raise ValueError('要求 RMSD 产物时须提供轨迹配置及 --allow-rmsd')
    if args.require_result == 'mmgbsa' and not args.allow_mmgbsa:
        raise ValueError('要求 MM/GBSA 产物时须提供 --allow-mmgbsa')
    cache = (args.models or default_models(root)).resolve(strict=True)
    ollama = shutil.which('ollama.exe')
    if not ollama or not cache.is_dir():
        raise RuntimeError('需要已安装 Ollama 及本地已下载的模型缓存')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    output = root / 'outputs' / 'md_agent' / f'{stamp}_{uuid4().hex[:8]}'
    output.mkdir(parents=True)
    print(f'Run: {output}', flush=True)
    state = {'status': 'running', 'project_id': config['project_id'], 'config': config, 'request': args.task,
             'python': sys.version.split()[0], 'package': None,
             'model': MODEL, 'think': args.think, 'allow_rmsd': args.allow_rmsd,
             'allow_mmgbsa': args.allow_mmgbsa, 'required_result': args.require_result,
             'tool_calls': [], 'gromacs_commands': []}
    report = output / 'run.json'
    save_json(report, state)
    server, port = None, None
    try:
        try:
            if not (SOURCE / 'pyproject.toml').is_file():
                state['package'] = package_version('md-agent-local')
        except PackageNotFoundError:
            pass
        analysis = GromacsAnalysis(config, files, output, state, root, args.gmx) if files else None
        endpoint = MMGBSAAnalysis(config['mmgbsa'], output, state) if config.get('mmgbsa') else None
        with socket.socket() as listener:
            listener.bind(('127.0.0.1', 0))
            port = listener.getsockname()[1]
        env = dict(os.environ, OLLAMA_HOST=f'127.0.0.1:{port}', OLLAMA_MODELS=str(cache),
                   OLLAMA_NO_CLOUD='1', OLLAMA_NUM_PARALLEL='1')
        with (output / 'ollama.log').open('wb') as log:
            server = subprocess.Popen([ollama, 'serve'], env=env, cwd=str(output), stdout=log,
                                      stderr=subprocess.STDOUT, creationflags=subprocess.CREATE_NO_WINDOW)
        for attempt in range(30):
            if server.poll() is not None:
                raise RuntimeError('Ollama 测试服务启动失败，见 ollama.log')
            try:
                state['ollama_version'] = api(port, 'version', timeout=2)['version']
                break
            except OSError:
                if attempt == 29:
                    raise RuntimeError('本机 Ollama 服务未就绪，见 ollama.log') from None
                time.sleep(1)
        models = api(port, 'tags').get('models')
        if not isinstance(models, list):
            raise RuntimeError('Ollama 未返回有效的模型列表')
        local_model = next((entry for entry in models if isinstance(entry, dict) and entry.get('name') == MODEL), None)
        if not local_model or not local_model.get('digest'):
            raise RuntimeError(f'本地缓存缺少 {MODEL}')
        state['model_digest'] = local_model['digest']
        state['reply'] = conversation(port, args, config, output, analysis, endpoint, state)
        state['status'] = 'completed'
    except Exception as exc:
        # Record unexpected backend failures too, then propagate the original exception.
        state.update(status='failed', error=str(exc))
        raise
    except KeyboardInterrupt:
        state.update(status='interrupted', error='用户中断本地任务')
        raise
    finally:
        try:
            stop_server(server, port, state)
        except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as exc:
            state['ollama_cleanup_error'] = str(exc)
        finally:
            save_json(report, state)
    print(state['reply'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True, help='项目输入配置 JSON')
    parser.add_argument('--task', required=True, help='中文任务描述')
    parser.add_argument('--workspace', type=Path, default=ROOT, help='输入路径和输出目录所属的工作区')
    parser.add_argument('--gmx', help='WSL Ubuntu 中的 gmx 命令名或绝对路径')
    parser.add_argument('--models', type=Path, help='Ollama 模型目录')
    parser.add_argument('--allow-rmsd', action='store_true', help='允许生成 RMSD 分析产物')
    parser.add_argument('--allow-mmgbsa', action='store_true',
                        help='仅限已安装专用适配器的本地归档，公开包不含该适配器')
    parser.add_argument('--require-result', choices=RESULT_TOOLS, help='要求实际生成对应产物，供验收或批处理使用')
    parser.add_argument('--think', action='store_true', help='启用模型思考模式')
    try:
        run_agent(parser.parse_args())
    except (OSError, RuntimeError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        print(f'MD-Agent: {error}', file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        sys.exit(130)


if __name__ == '__main__':
    main()
