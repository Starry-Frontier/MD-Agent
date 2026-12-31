"""Assemble reviewed public sources and check installed payloads without importing the project."""

import argparse
import base64
import csv
from email.parser import BytesParser
import hashlib
from io import StringIO
from pathlib import Path
import re
import subprocess
from unicodedata import normalize
from urllib.parse import unquote
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[1]
MODULES = {
    'md_agent.py': 'md_agent.py',
    'md_agent_demo/__init__.py': 'examples/public_rmsd/__init__.py',
    'md_agent_demo/__main__.py': 'examples/public_rmsd/__main__.py',
    'md_agent_demo/fixture.py': 'examples/public_rmsd/fixture.py',
}
PUBLIC = {
    *MODULES.values(), '.gitattributes', '.gitignore', '.github/workflows/ci.yml',
    'README.md', 'PUBLIC_EXAMPLE.md', 'LICENSE', 'SECURITY.md', 'pyproject.toml',
    'tools/release.py', 'tests/check_public_run.py', 'tests/test_agent.py', 'tests/gromacs_smoke.py',
}
LOCAL = re.compile(
    r'(?i)(?:\b[a-z]:[\\/]|/mnt/[a-z](?:/|\s|$)|/(?:home|Users|Volumes)/[^/\s]+/|'
    r'/(?:root|private/var)/[^\s/]+|file:/{2,}|\\\\[^\\\s]+\\[^\\\s]+|'
    r'[\w.+-]+@[\w.-]+\.[a-z]{2,}|-----BEGIN (?:[A-Z ]+ )?PRIVATE KEY-----|'
    r'://[^\s/]+:[^\s/]+@|\b[a-f0-9]{64}\b)'
)


def check(condition, problem):
    if not condition:
        raise SystemExit(problem)


def canonical(line):
    return normalize('NFKC', unquote(unquote(line))).replace(r'\/', '/').casefold()


def check_text(name, data, terms=()):
    check(len(data) <= 256 * 1024 and b'\0' not in data, f'Unexpected binary or large file: {name}')
    for line_no, line in enumerate(data.decode('utf-8').splitlines(), 1):
        # The workflow uses a pinned checksum for a public scanner archive.
        if name == '.github/workflows/ci.yml' and re.fullmatch(
                r' +echo "[a-f0-9]{64}  \$archive" \| sha256sum -c -', line):
            continue
        text = canonical(line)
        check(not LOCAL.search(text) and not any(term in text for term in terms),
              f'Review local identifier, path, contact, credential or fingerprint: {name}:{line_no}')


def sources(tracked, terms):
    if tracked:
        check(not subprocess.check_output(['git', 'rev-parse', '--show-prefix'], cwd=ROOT).strip(),
              'Run this check in a standalone project repository, not a subdirectory of a larger repository.')
        result = subprocess.check_output(['git', 'ls-files', '--stage', '-z'], cwd=ROOT)
        index = {}
        for entry in result.rstrip(b'\0').split(b'\0') if result else ():
            header, name = entry.split(b'\t', 1)
            mode, blob, stage = header.split()
            check(stage == b'0' and mode in (b'100644', b'100755'), 'Unexpected Git index entry')
            index[name.decode('utf-8')] = blob.decode('ascii')
        check(index.keys() == PUBLIC, 'Tracked files differ from the reviewed list. Inspect git ls-files locally.')
        check(subprocess.run(['git', 'diff', '--quiet', '--', '.'], cwd=ROOT).returncode == 0,
              'Working files differ from the Git index. Review the staged content before packaging.')
    data = {}
    for name in sorted(PUBLIC):
        path = ROOT / name
        check(path.is_file() and path.resolve() == path and not path.is_symlink(),
              f'Expected regular source file: {name}')
        data[name] = path.read_bytes()
        check_text(name, data[name], terms)
        if tracked:
            # Git can skip worktree checks for assume-unchanged files. Compare actual staged bytes.
            staged = subprocess.check_output(['git', 'cat-file', 'blob', index[name]], cwd=ROOT)
            check(staged.replace(b'\r\n', b'\n') == data[name].replace(b'\r\n', b'\n'),
                  f'Working files differ from the Git index: {name}')
    return data


def project_info(data):
    text = data['pyproject.toml'].decode('utf-8')
    try:
        import tomllib
    except ImportError:
        # The project's metadata uses simple string literals and lists on Python 3.9/3.10.
        from ast import literal_eval
        from configparser import ConfigParser
        config = ConfigParser(interpolation=None)
        config.read_string(text)
        project = {key: literal_eval(value) for key, value in config['project'].items()}
        project['scripts'] = {key: literal_eval(value) for key, value in config['project.scripts'].items()}
        return project
    return tomllib.loads(text)['project']


def check_metadata(content, prefix, data, project):
    fields = {name[len(prefix) + 1:]: raw for name, raw in content.items() if name.startswith(prefix + '/')}
    meta = BytesParser().parsebytes(fields['METADATA'])
    expected = {'Name': project['name'], 'Version': project['version'], 'Requires-Python': project['requires-python'],
                'Summary': project['description'], 'License-Expression': 'MIT', 'License-File': 'LICENSE'}
    check(all(meta.get_all(k) == [v] for k, v in expected.items())
          and not meta.get_all('Requires-Dist') and not project.get('dependencies')
          and project['license'] == 'MIT' and project['license-files'] == ['LICENSE'],
          'Wheel metadata differs from the approved project')
    check(meta.get_payload(decode=True).strip().splitlines() == data['README.md'].strip().splitlines(),
          'Wheel description differs from README')
    check(fields['licenses/LICENSE'].splitlines() == data['LICENSE'].splitlines(), 'Wheel license differs from source')
    scripts = ['[console_scripts]'] + [f'{k} = {v}' for k, v in sorted(project['scripts'].items())]
    check(fields['entry_points.txt'].decode('utf-8').strip().splitlines() == scripts, 'Unexpected CLI entry points')
    wheel = BytesParser().parsebytes(fields['WHEEL'])
    check(wheel.get_all('Tag') == ['py3-none-any'] and wheel.get_all('Root-Is-Purelib') == ['true'],
          'Unexpected wheel compatibility tags')
    record = f'{prefix}/RECORD'
    rows = list(csv.reader(StringIO(fields['RECORD'].decode('utf-8'), newline=''), strict=True))
    expected_rows = {(record, '', '')}
    for name, raw in content.items():
        if name != record:
            digest = base64.urlsafe_b64encode(hashlib.sha256(raw).digest()).decode('ascii').rstrip('=')
            expected_rows.add((name, 'sha256=' + digest, str(len(raw))))
    check(len(rows) == len(expected_rows) and set(map(tuple, rows)) == expected_rows,
          'Wheel RECORD does not match the actual files, digests or lengths')


def check_wheel(directory, data, terms):
    project = project_info(data)
    distribution = f"md_agent_local-{project['version']}"
    wheels = [p for p in directory.iterdir() if p.suffix.lower() == '.whl']
    check(len(wheels) == 1 and wheels[0].is_file() and not wheels[0].is_symlink(),
          'Expect one wheel in a fresh output directory')
    check(project['name'] == 'md-agent-local' and wheels[0].name == f'{distribution}-py3-none-any.whl',
          'Wheel filename differs from the project name, version or compatibility tags')
    with ZipFile(wheels[0]) as wheel:
        members = wheel.namelist()
        prefix = f'{distribution}.dist-info'
        fields = {'METADATA', 'WHEEL', 'entry_points.txt', 'top_level.txt', 'RECORD', 'licenses/LICENSE'}
        expected = set(MODULES) | {f'{prefix}/{name}' for name in fields}
        check(len(members) == len(expected) and set(members) == expected, 'Unreviewed wheel contents')
        check(not wheel.comment, 'Unexpected archive comment')
        content = {}
        for info in wheel.infolist():
            check(info.file_size <= 256 * 1024 and not info.comment and not info.extra
                  and (info.external_attr >> 16) & 0o170000 in (0, 0o100000), 'Unexpected wheel entry')
            content[info.filename] = wheel.read(info)
            check_text(info.filename, content[info.filename], terms)
        for module, origin in MODULES.items():
            check(content[module] == data[origin], f'Wheel differs from source: {module}')
        check_metadata(content, prefix, data, project)
        print(f'Checked {len(members)} wheel entries, metadata, entry points and RECORD')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tracked', action='store_true')
    parser.add_argument('--source-zip', type=Path)
    parser.add_argument('--wheel-dir', type=Path)
    parser.add_argument('--private-terms', type=Path, help='Optional local exclusion list outside the repository')
    args = parser.parse_args()
    terms = set()
    if args.private_terms:
        local = args.private_terms.resolve(strict=True)
        check(ROOT not in local.parents and local.is_file(), 'Keep exclusion lists outside the repository')
        terms = {canonical(line.strip()) for line in local.read_text(encoding='utf-8-sig').splitlines()
                 if line.strip()}
        check(terms, 'The exclusion list is empty')
    data = sources(args.tracked, terms)
    if args.wheel_dir:
        check_wheel(args.wheel_dir, data, terms)
    if args.source_zip:
        with ZipFile(args.source_zip, 'x', compression=ZIP_DEFLATED) as archive:
            for name, content in data.items():
                archive.writestr(name, content)
        with ZipFile(args.source_zip) as archive:
            check({name: archive.read(name) for name in archive.namelist()} == data,
                  'Source archive mismatch')
    print(f'Checked {len(data)} reviewed source files')


if __name__ == '__main__':
    try:
        main()
    except (BadZipFile, csv.Error, UnicodeError, KeyError, OSError, ValueError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f'Release check failed ({type(exc).__name__})') from None
