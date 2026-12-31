"""Exercise the installed trajectory tools with native Linux GROMACS, without Ollama."""

import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import md_agent as agent
from md_agent_demo.fixture import generate


def linux_command(directory, executable, *args):
    return [executable or 'gmx', *args]


class GromacsSmoke(unittest.TestCase):
    @patch.object(agent, 'wsl_path', str)
    @patch.object(agent, 'gmx_command', linux_command)
    def test_synthetic_trajectory(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name).resolve()

        def run_gmx(*args, selections=''):
            subprocess.run(['gmx', *args], input=selections, text=True, cwd=root, check=True, timeout=90)

        generate(root, run_gmx)
        project = root / 'project.json'
        agent.save_json(project, {'project_id': 'test', 'trajectory': 'trajectory.xtc', 'tpr': 'reference.tpr'})
        config, files = agent.load_project(project, root)
        analysis = agent.GromacsAnalysis(config, files, root, {'gromacs_commands': []}, root=root)
        try:
            info = analysis.inspect()
            self.assertEqual((info['atoms'], info['frames'], info['frame_interval_ps']), (12, 11, 10))
            result = analysis.rmsd(20)
            self.assertEqual((result['ca_atoms'], result['frames']), (12, 6))
            self.assertAlmostEqual(result['mean_nm'], 0.05, delta=1e-5)
            with (root / 'ca_rmsd.csv').open(encoding='utf-8', newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([float(r['time_ps']) for r in rows], list(range(0, 101, 20)))
            # The radius increases 0.010 nm every 10 ps after aligning the cloud.
            for i, row in enumerate(rows):
                self.assertAlmostEqual(float(row['rmsd_nm']), 0.02 * i, delta=1e-5)
            print(f"GROMACS {info['gromacs_version']} passed all 6 RMSD checks")
        except Exception:
            for log in sorted(root.glob('*.log')):
                print(log.name, log.read_text(encoding='utf-8', errors='replace')[-2000:])
            raise


if __name__ == '__main__':
    unittest.main()
