"""Run a local Qwen and GROMACS acceptance test using only synthetic data."""

import argparse
import csv
from importlib.metadata import version
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
from uuid import uuid4

from md_agent import MODEL, default_models, file_hash, gmx_command, save_json
from .fixture import generate


PROJECT = 'public-rmsd'
INPUTS = {'trajectory': 'inputs/trajectory.xtc', 'tpr': 'inputs/reference.tpr'}
TASK = ('先核验当前项目的原始轨迹，再计算蛋白 Cα RMSD，每 20 ps 取一帧。'
        '分别报告原始轨迹总帧数和 RMSD 采样帧数。')
TOLERANCE_NM = 1e-5


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(run_dir, config, fixture, *, archived=None):
    """Validate the tool trace, artifacts and analytical reference independently of the reply."""
    try:
        return _verify(run_dir.resolve(), config, fixture, archived)
    except (KeyError, TypeError, IndexError, OverflowError, csv.Error) as exc:
        raise ValueError('验收文件结构或数值无效') from exc


def _verify(run_dir, config, fixture, archived):
    root = run_dir.parent.parent.parent
    require(run_dir.parent == root / 'outputs' / 'md_agent', '验收目录不符')
    for name in ('run.json', 'ca_rmsd.csv', 'ca_rmsd.xvg'):
        path = run_dir / name
        require(path.is_file() and path.resolve() == path.absolute(), f'缺少或无效的验收文件 {name}')
    require(json.loads((root / 'project.json').read_text(encoding='utf-8')) == config,
            '实际输入配置与传入配置不符')
    state = json.loads((run_dir / 'run.json').read_text(encoding='utf-8'))
    require(state['status'] == 'completed' and state['config'] == config and
            state['project_id'] == config['project_id'] == PROJECT, '运行状态或输入配置不符')
    # Older runs recorded environment versions in acceptance.json only.
    versions = state if 'python' in state or 'package' in state else archived
    if versions is None:
        versions = {'python': sys.version.split()[0], 'package': version('md-agent-local')}
    for key in ('package', 'python'):
        require(isinstance(versions.get(key), str) and versions[key].strip(), '验收版本字段无效')
        if archived is not None:
            require(versions[key] == archived.get(key), '运行与验收版本不一致')
    require(state['model'] == MODEL and state['model_digest'], '模型记录不符')
    calls = state['tool_calls']
    names = [call['name'] for call in calls]
    require(names == ['inspect_trajectory', 'calculate_ca_rmsd'], '工具调用顺序不符')
    require(calls[0]['arguments'] == {'project_id': PROJECT} and
            calls[1]['arguments'] == {'project_id': PROJECT, 'stride_ps': 20}, '工具调用参数不符')
    inspection, result = [call['result'] for call in calls]
    require(inspection['ok'] is True and result['ok'] is True, '工具执行状态不符')
    require(inspection['frames'] == 11 and
            inspection['frame_interval_ps'] == 10 and inspection['last_time_ps'] == 100 and
            inspection['atoms'] == inspection['reference_atoms'] == result['ca_atoms'] == fixture['atoms'] == 12,
            '轨迹帧数、时间或 Cα 原子数不符')
    require(result['frames'] == 6 and result['stride_ps'] == 20, '采样帧数或间隔不符')
    for key, relative in INPUTS.items():
        source = state['source_files'][key]
        path = root / relative
        require(config[key] == source['path'] == relative and path.is_file() and
                path.resolve() == path.absolute(), f'缺少或无效的输入文件 {relative}')
        require(file_hash(path) == source['sha256'] == config[key + '_sha256'] and
                path.stat().st_size == source['bytes'], '输入哈希或文件大小不符')
    require(inspection['reference_sha256'] == config['tpr_sha256'], '参考结构哈希不符')
    require(result['series'] == 'ca_rmsd.csv' and result['raw_series'] == 'ca_rmsd.xvg',
            '输出文件名不符')
    with (run_dir / 'ca_rmsd.csv').open(encoding='utf-8', newline='') as stream:
        reader = csv.reader(stream, strict=True)
        require(next(reader, None) == ['time_ps', 'rmsd_nm'], 'CSV 表头不符')
        rows = []
        for row in reader:
            require(len(row) == 2, 'CSV 列数不符')
            rows.append(tuple(map(float, row)))
    raw = [tuple(map(float, line.split())) for line in
           (run_dir / 'ca_rmsd.xvg').read_text(encoding='ascii').splitlines()
           if line.strip() and not line.lstrip().startswith(('#', '@'))]
    require(raw == rows and [t for t, _ in rows] == list(range(0, 101, 20)), 'XVG、CSV 或采样时间不符')
    expected = fixture['expected_nm'][::2]
    require(len(expected) == len(rows) and all(math.isfinite(v) and v >= 0 for _, v in rows), 'RMSD 数据无效')
    errors = [abs(v - ref) for (_, v), ref in zip(rows, expected)]
    require(max(errors) <= TOLERANCE_NM, f'RMSD 与解析值最大绝对差 {max(errors)} nm 超限')
    values = [v for _, v in rows]
    summary = {'mean_nm': statistics.mean(values), 'min_nm': min(values), 'max_nm': max(values),
               'last_nm': values[-1], 'first_time_ps': rows[0][0], 'last_time_ps': rows[-1][0]}
    require(all(type(result[k]) in (int, float) and result[k] == v for k, v in summary.items()),
            'RMSD 摘要与曲线不符')
    require(abs(summary['mean_nm'] - 0.05) <= TOLERANCE_NM, 'RMSD 均值不符')
    return {'status': 'passed', 'case': PROJECT, 'package': versions['package'],
            'python': versions['python'], 'model': state['model'], 'model_digest': state['model_digest'],
            'ollama': state['ollama_version'], 'gromacs': inspection['gromacs_version'], 'tools': names,
            'atoms': inspection['atoms'], 'input_frames': inspection['frames'], 'samples': len(rows),
            'time_ps': [t for t, _ in rows], 'expected_nm': expected, 'observed_nm': [v for _, v in rows],
            'mean_nm': result['mean_nm'], 'max_abs_error_nm': max(errors), 'tolerance_nm': TOLERANCE_NM,
            'sha256': {name: file_hash(run_dir / name) for name in ('ca_rmsd.csv', 'ca_rmsd.xvg', 'run.json')},
            'run': run_dir.name}


def run_example(root, gmx, models):
    inputs = root / 'inputs'
    inputs.mkdir()

    def run_gmx(*args, selections=''):
        log = inputs / (args[0] + '.log')
        with log.open('wb') as stream:
            proc = subprocess.run(gmx_command(inputs, gmx, *args), cwd=inputs, timeout=120,
                                  input=selections.encode('ascii'), stdout=stream, stderr=subprocess.STDOUT)
        require(proc.returncode == 0, f'GROMACS {args[0]} 失败，见 {log}')

    fixture = generate(inputs, run_gmx)
    config = {'project_id': PROJECT, **INPUTS}
    for key in INPUTS:
        config[key + '_sha256'] = file_hash(root / config[key])
    save_json(root / 'project.json', config)
    # Isolated import requires a real installation and excludes the working directory and PYTHONPATH.
    command = [sys.executable, '-I', '-X', 'utf8', '-m', 'md_agent', '--workspace', str(root),
               '--config', 'project.json', '--models', str(models), '--gmx', gmx, '--allow-rmsd',
               '--require-result', 'rmsd', '--task', TASK]
    proc = subprocess.run(command, cwd=root)
    require(proc.returncode == 0, f'MD-Agent 退出码 {proc.returncode}，请检查 {root} 下的日志')
    runs = list((root / 'outputs' / 'md_agent').glob('*/run.json'))
    require(len(runs) == 1, '预期恰好一次 Agent 运行')
    return verify(runs[0].parent, config, fixture)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('public-demo'), help='每次验收在此目录新建子目录')
    parser.add_argument('--gmx', default='gmx', help='WSL Ubuntu 中的 gmx 命令名或绝对路径')
    parser.add_argument('--models', type=Path, help='本地 Ollama 模型目录')
    args = parser.parse_args()
    root = args.output.resolve() / uuid4().hex[:12]
    root.mkdir(parents=True)
    print(f'Example directory: {root}', flush=True)
    report = root / 'acceptance.json'
    try:
        models = (args.models or default_models(root)).resolve(strict=True)
        result = run_example(root, args.gmx, models)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        save_json(report, {'status': 'failed', 'error': str(exc)})
        raise SystemExit(str(exc)) from exc
    save_json(report, result)
    print(f"PASS  max_abs_error_nm={result['max_abs_error_nm']:.3g}  {report}")


if __name__ == '__main__':
    main()
