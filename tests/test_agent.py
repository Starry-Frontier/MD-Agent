"""Offline checks for an installed MD-Agent. No WSL, model or simulation data needed."""

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch

import md_agent as agent
from md_agent_demo.fixture import generate


class WorkspaceTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve() / 'test project'
        self.root.mkdir()


class TrajectoryTests(WorkspaceTest):
    def setUp(self):
        super().setUp()
        self.config = dict(project_id='demo', trajectory='frames.xtc', tpr='ref.tpr')
        for name in ('frames.xtc', 'ref.tpr'):
            (self.root / name).write_text(name, encoding='ascii')

    def load(self, **overrides):
        path = self.root / 'project.json'
        agent.save_json(path, {**self.config, **overrides})
        config, files = agent.load_project(path, self.root)
        return agent.GromacsAnalysis(config, files, self.root, {}, root=self.root)

    def test_invalid_configuration(self):
        for change in (dict(project_id=' '), dict(trajectory='ref.tpr'),
                       dict(trajectory_group='System'), dict(tpr_sha256='invalid'),
                       dict(trajectory_index_sha256='0' * 64), dict(trajectory_index=False)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.load(**change)

    def test_project_cannot_supply_a_private_adapter(self):
        config = self.root / 'project.json'
        agent.save_json(config, {'project_id': 'demo', 'mmgbsa': {'profile': 'sample', 'frames': [{}]}})
        agent.save_json(self.root / 'mmgbsa.local.json', {'profile': 'sample'})
        with patch.object(agent, 'PRIVATE', None), self.assertRaisesRegex(ValueError, '未安装本地 MM/GBSA'):
            agent.load_project(config, self.root)

    def test_bad_runtime_file_does_not_prevent_help(self):
        script = self.root / 'md_agent.py'
        shutil.copyfile(agent.__file__, script)
        agent.save_json(self.root / 'runtime.local.json', {})
        def cli(*args):
            return subprocess.run([sys.executable, '-I', '-X', 'utf8', str(script), *args],
                                  cwd=self.root, capture_output=True, encoding='utf-8', timeout=20)
        self.assertEqual(cli('--help').returncode, 0)
        failure = cli('--config', 'any.json', '--task', 'test')
        self.assertNotEqual(failure.returncode, 0)
        self.assertIn('private_directory', failure.stderr)
        self.assertNotIn('Traceback', failure.stderr)

    def test_invalid_archive_frames_rejected_locally(self):
        frame = {'replica': 'sample', 'selected_frame': 1}
        with patch.object(agent, 'local_adapter', return_value={'profile': 'test'}):
            for frames in ([None], [frame, frame], [dict(frame, selected_frame=True)],
                           [dict(frame, selected_frame=0)], [dict(frame, replica=['sample'])]):
                with self.subTest(frames=frames), self.assertRaises(ValueError):
                    self.load(mmgbsa={'profile': 'test', 'frames': frames})

    def test_runtime_settings_require_an_external_directory(self):
        source = self.root / 'source'
        private = self.root / 'settings'
        source.mkdir()
        private.mkdir()
        agent.save_json(self.root / 'runtime.local.json', {'private_directory': 'settings'})
        with patch.object(agent, 'SOURCE', source):
            self.assertEqual(agent.runtime_settings(), (None, {}))
            agent.save_json(source / 'runtime.local.json', {'private_directory': '.'})
            with self.assertRaises(ValueError):
                agent.runtime_settings()
            agent.save_json(source / 'runtime.local.json', {'private_directory': '../settings'})
            agent.save_json(private / 'runtime.json', {'workspace': '..'})
            self.assertEqual(agent.runtime_settings(), (private, {'workspace': '..'}))

    def test_existing_file_outside_workspace(self):
        (self.root.parent / 'outside.xtc').write_bytes(b'outside')
        with self.assertRaises(ValueError):
            self.load(trajectory='../outside.xtc')

    def test_changed_trajectory_stops_before_analysis(self):
        path = self.root / 'frames.xtc'
        analysis = self.load(trajectory_sha256=agent.file_hash(path))
        path.write_bytes(b'changed')
        with patch.object(analysis, 'run', return_value='GROMACS version: test') as run:
            with self.assertRaisesRegex(ValueError, 'trajectory SHA-256'):
                analysis.inspect()
            run.assert_called_once_with('gmx_version', '--version')
        self.assertIsNone(analysis.inspection)

    def test_rmsd_requires_inspection_and_compatible_stride(self):
        analysis = self.load()
        with patch.object(analysis, 'run') as run:
            with self.assertRaises(ValueError):
                analysis.rmsd(20)
            analysis.inspection = {'frame_interval_ps': 10}
            for stride in (15, 0, 20.0, True):
                with self.subTest(stride=stride), self.assertRaises(ValueError):
                    analysis.rmsd(stride)
            run.assert_not_called()

    def test_unexpected_output_interval_is_rejected(self):
        analysis = self.load()
        analysis.inspection = {'frame_interval_ps': 10}
        (self.root / 'ca_rmsd.xvg').write_text('0 0\n30 0.03\n', encoding='ascii')
        with patch.object(agent, 'wsl_path', str), patch.object(analysis, 'run', return_value=''):
            with self.assertRaisesRegex(ValueError, 'ca_rmsd.xvg'):
                analysis.rmsd(20)
        self.assertFalse((self.root / 'ca_rmsd.csv').exists())

    def test_trajectory_time_and_index_checks(self):
        (self.root / 'groups.ndx').write_text('[ 1 ]\n1 2 3\n[ other ]\n4 5 6\n', encoding='ascii')
        def inspect(log):
            obj = self.load(trajectory_index='groups.ndx', trajectory_group='1')
            def run(label, *args, selections=''):
                if label == 'gmx_version':
                    return 'GROMACS version: sample'
                if label == 'convert_tpr':
                    path = self.root / args[args.index('-n') + 1]
                    self.assertEqual(agent.index_atoms(path, 'ValidatedAtoms'), [1, 2, 3])
                    self.assertEqual(selections, '0\n')
                    (self.root / 'analysis_reference.tpr').write_bytes(b'test')
                if label == 'check_reference':
                    (self.root / 'reference_atom_count.xvg').write_text('0 3\n', encoding='ascii')
                return log
            with patch.object(obj, 'run', side_effect=run), patch.object(agent, 'wsl_path', str):
                obj.inspect()
            return obj
        good = 'Reading frame 0 time 5\n# Atoms 3\nLast frame 10 time 105\nCoords 11 10\n'
        for bad in ('Coords 11 0', 'Coords 11 -10', 'Coords 11', 'Coords 10 10',
                    "Coords 11 10\nTimesteps at t=10 don't match (10, 15)"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                inspect(good.replace('Coords 11 10', bad))
        obj = inspect(good)
        self.assertEqual(obj.inspection['first_time_ps'], 5)
        obj.reference.write_bytes(b'edit')
        with self.assertRaisesRegex(RuntimeError, '参考拓扑'):
            obj.rmsd(20)

    def test_nonzero_time_origin_and_complete_fit_group(self):
        obj = self.load()
        obj.inspection = dict(frames=12, atoms=12, first_time_ps=5, last_time_ps=115, frame_interval_ps=10)
        samples = list(range(5, 106, 20))
        log = "Group 3 ( C-alpha ) has 12 elements\n" + "Selected 3: 'C-alpha'\n" * 2
        def calculate(times, selection):
            (self.root / 'ca_rmsd.xvg').write_text(''.join(f'{t} 0.01\n' for t in times), encoding='ascii')
            with patch.object(agent, 'wsl_path', str), patch.object(obj, 'run', return_value=selection):
                return obj.rmsd(20)
        for times, selected in ((samples[:-1], log), ([t + 1 for t in samples], log),
                                (samples, log.replace("3: 'C-alpha'", "0: 'System'", 1))):
            with self.assertRaises(ValueError):
                calculate(times, selected)
            self.assertFalse((self.root / 'ca_rmsd.csv').exists())
        self.assertEqual(calculate(samples, log)['last_time_ps'], 105)

    def test_synthetic_coordinates_match_theoretical_radii(self):
        reference = generate(self.root, Mock())
        lines = (self.root / 'frames.gro').read_text(encoding='ascii').splitlines()
        self.assertEqual(len(lines), 11 * 15)
        for i in range(11):
            block = lines[i * 15:(i + 1) * 15]
            points = [tuple(map(float, row.split()[-3:])) for row in block[2:-1]]
            center = [sum(axis) / len(points) for axis in zip(*points)]
            self.assertEqual(len(set(points)), 12)
            self.assertAlmostEqual(reference['expected_nm'][i], 0.01 * i)
            for point in points:
                self.assertAlmostEqual(math.dist(point, center), 0.4 + 0.01 * i)


def tool_call(name, project_id='demo', **kwargs):
    function = {'name': name, 'arguments': {'project_id': project_id, **kwargs}}
    return {'message': {'role': 'assistant', 'tool_calls': [{'function': function}]}}


class ConversationTests(WorkspaceTest):
    def setUp(self):
        super().setUp()
        self.args = SimpleNamespace(task='test', think=False, require_result='rmsd',
                                    allow_rmsd=True, allow_mmgbsa=False)
        self.analysis = Mock(spec=agent.GromacsAnalysis)
        self.analysis.inspect.return_value = {'ok': True, 'frames': 11}
        self.analysis.rmsd.return_value = {'ok': True, 'frames': 6}
        self.inspect = tool_call('inspect_trajectory')
        self.compute = tool_call('calculate_ca_rmsd', stride_ps=20)

    def chat(self, *responses):
        final = {'message': {'role': 'assistant', 'content': 'done'}}
        with patch.object(agent, 'api', side_effect=[*responses, final]):
            return agent.conversation(0, self.args, {'project_id': 'demo'}, self.root,
                                      self.analysis, None, {'tool_calls': []})

    def test_required_result_cannot_be_replaced_by_text_or_inspection(self):
        for responses in ((), (self.inspect,)):
            with self.subTest(responses=responses), self.assertRaisesRegex(RuntimeError, 'calculate_ca_rmsd'):
                self.chat(*responses)

    def test_unauthorized_calculation(self):
        self.args.allow_rmsd = False
        self.args.require_result = None
        with self.assertRaises(ValueError):
            self.chat(self.inspect, self.compute)
        self.analysis.rmsd.assert_not_called()

    def test_truncated_or_malformed_reply_never_executes(self):
        for response in (dict(self.inspect, done_reason='length'), dict(self.inspect, done=False),
                         {'message': None}, {'message': {'content': '  '}},
                         {'message': {'tool_calls': [None]}}, {'message': {'tool_calls': 'x'}},
                         tool_call([])):
            with self.subTest(response=response), self.assertRaises((RuntimeError, ValueError)):
                self.chat(response)
        self.assertEqual(self.analysis.method_calls, [])

    def test_failed_or_skipped_inspection_stops_calculation(self):
        with self.assertRaisesRegex(ValueError, 'inspect_trajectory'):
            self.chat(self.compute)
        self.analysis.inspect.return_value = {'ok': False}
        with self.assertRaisesRegex(RuntimeError, 'inspect_trajectory'):
            self.chat(self.inspect, self.compute)
        self.analysis.rmsd.assert_not_called()

    def test_bad_response_and_unload_failure_preserve_status(self):
        args = self.args
        args.workspace = args.models = self.root
        args.gmx = None
        args.config = self.root / 'project.json'
        for filename in ('t.xtc', 'r.tpr'):
            (self.root / filename).write_bytes(b'test')
        agent.save_json(args.config, dict(project_id='demo', trajectory='t.xtc', tpr='r.tpr'))
        server = Mock()
        server.poll.return_value = None
        server.wait.side_effect = [subprocess.TimeoutExpired('test', 10), 0]
        replies = [{'version': 'sample'}, {'models': [{'name': agent.MODEL, 'digest': 'sample'}]},
                   {'message': None}, ValueError('invalid unload response')]
        with patch.object(agent.shutil, 'which', return_value='test'), \
                patch.object(agent.subprocess, 'CREATE_NO_WINDOW', 0, create=True), \
                patch.object(agent.subprocess, 'Popen', return_value=server), \
                patch.object(agent, 'api', side_effect=replies), self.assertRaisesRegex(RuntimeError, '消息'):
            agent.run_agent(args)
        server.terminate.assert_called_once()
        server.kill.assert_called_once()
        state = json.loads(next(self.root.glob('outputs/md_agent/*/run.json')).read_text(encoding='utf-8'))
        self.assertEqual(state['status'], 'failed')
        self.assertIs(state['model_unload_acknowledged'], False)

    def test_wrong_project_or_unexpected_arguments(self):
        for request in (tool_call('inspect_trajectory', 'other'), tool_call('inspect_trajectory', extra=True)):
            with self.subTest(request=request), self.assertRaises(ValueError):
                self.chat(request)
        self.analysis.inspect.assert_not_called()

    def test_duplicate_calculation_runs_only_once(self):
        with self.assertRaises(ValueError):
            self.chat(self.inspect, self.compute, self.compute)
        self.analysis.rmsd.assert_called_once_with(20)

    def test_successful_sequence_records_results(self):
        self.assertEqual(self.chat(self.inspect, self.compute), 'done')
        self.assertEqual(self.analysis.method_calls, [call.inspect(), call.rmsd(20)])
        report = json.loads((self.root / 'run.json').read_text(encoding='utf-8'))
        self.assertEqual([item['result']['frames'] for item in report['tool_calls']], [11, 6])


if __name__ == '__main__':
    unittest.main()
