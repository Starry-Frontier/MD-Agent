"""Recheck a real demo and ensure modified copies fail for the intended reasons."""

import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from md_agent_demo.__main__ import verify


def check(example):
    config = json.loads((example / 'project.json').read_text(encoding='utf-8'))
    report = json.loads((example / 'acceptance.json').read_text(encoding='utf-8'))
    run_id = report.get('run') if isinstance(report, dict) else None
    if not isinstance(run_id, str) or not run_id or Path(run_id).name != run_id or run_id == '..':
        raise ValueError('验收记录缺少有效的运行编号')
    run = example / 'outputs' / 'md_agent' / run_id
    fixture = {'atoms': 12, 'expected_nm': [i / 100 for i in range(11)]}
    if verify(run, config, fixture, archived=report) != report:
        raise ValueError('验收记录与实测文件不一致')
    print('PASS  original run')

    def expect_rejection(name, message, patch):
        with TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            copy = root / 'outputs' / 'md_agent' / run_id
            copy.mkdir(parents=True)
            (root / 'inputs').mkdir()
            for filename in ('project.json', 'inputs/trajectory.xtc', 'inputs/reference.tpr'):
                shutil.copyfile(example / filename, root / filename)
            for filename in ('run.json', 'ca_rmsd.csv', 'ca_rmsd.xvg'):
                shutil.copyfile(run / filename, copy / filename)
            patch(copy)
            try:
                verify(copy, config, fixture, archived=report)
            except ValueError as exc:
                if message not in str(exc):
                    raise
                print('PASS  rejected ' + name)
                return
            raise AssertionError('Unexpected pass for ' + name)

    def edit_state(patch):
        def apply(copy):
            path = copy / 'run.json'
            state = json.loads(path.read_text(encoding='utf-8'))
            patch(state)
            path.write_text(json.dumps(state), encoding='utf-8')
        return apply

    def change_curves(copy, index, value):
        # Change BOTH artifacts to check the analytical reference, not just file agreement.
        for suffix, sep in [('csv', ','), ('xvg', ' ')]:
            path = copy / ('ca_rmsd.' + suffix)
            lines = path.read_text(encoding='ascii').splitlines()
            target = 2 if suffix == 'csv' else 1
            columns = lines[target].split(',' if suffix == 'csv' else None)
            columns[index] = value
            lines[target] = sep.join(columns)
            path.write_text('\n'.join(lines) + '\n', encoding='ascii')

    expect_rejection('missing calculation', '工具调用顺序', edit_state(lambda s: s['tool_calls'].pop()))
    expect_rejection('incorrect stride', '工具调用参数',
                     edit_state(lambda s: s['tool_calls'][1]['arguments'].update(stride_ps=15)))
    expect_rejection('incorrect input digest', '输入哈希',
                     edit_state(lambda s: s['source_files']['trajectory'].update(sha256='0' * 64)))
    expect_rejection('incorrect time', '采样时间', lambda d: change_curves(d, 0, '15'))
    expect_rejection('incorrect RMSD', '解析值', lambda d: change_curves(d, 1, '0.05'))
    expect_rejection('modified trajectory', '输入哈希',
                     lambda d: (d.parents[2] / 'inputs/trajectory.xtc').write_bytes(b'changed'))
    expect_rejection('missing topology', '缺少或无效的输入文件',
                     lambda d: (d.parents[2] / 'inputs/reference.tpr').unlink())
    expect_rejection('missing XVG', '缺少或无效的验收文件', lambda d: (d / 'ca_rmsd.xvg').unlink())
    expect_rejection('invalid success flag', '工具执行状态',
                     edit_state(lambda s: s['tool_calls'][1]['result'].update(ok='false')))
    expect_rejection('inconsistent mean', '摘要与曲线',
                     edit_state(lambda s: s['tool_calls'][1]['result'].update(mean_nm=0.050009)))
    expect_rejection('inconsistent maximum', '摘要与曲线',
                     edit_state(lambda s: s['tool_calls'][1]['result'].update(max_nm=0.8)))
    expect_rejection('extra CSV column', 'CSV 列数', lambda d: change_curves(d, 1, '0.02,0'))
    expect_rejection('missing CSV column', 'CSV 列数', lambda d:
                     (d / 'ca_rmsd.csv').write_text('time_ps,rmsd_nm\n0\n', encoding='ascii'))
    expect_rejection('incorrect package version', '运行与验收版本不一致',
                     edit_state(lambda s: s.update(package='wrong', python=report['python'])))
    expect_rejection('incorrect Python version', '运行与验收版本不一致',
                     edit_state(lambda s: s.update(package=report['package'], python='wrong')))


if __name__ == '__main__':
    try:
        check(Path(sys.argv[1]).resolve(strict=True))
    except (OSError, ValueError, IndexError) as exc:
        raise SystemExit(str(exc)) from exc
