"""Dispatch public lead commands to recorded Design #4 (lead) and Design #3 entry points."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile

from .io import child_env, require_assertions


def verify_design4(repo):
    """Check recorded Design #4 bytes without optimization, inference or network access."""
    require_assertions('Lead verification')
    result = subprocess.run(
        [sys.executable, str(Path(repo) / 'designs/design-4/verify_results.py')],
        cwd=repo, capture_output=True, text=True, env=child_env(),
    )
    if result.returncode:
        raise ValueError('Design #4 verification failed:\n' + result.stdout + result.stderr)
    lines = [ln for ln in result.stdout.splitlines() if ln.strip()]
    # verify_results.py prints selection JSON then final pretty JSON; parse the last JSON object
    raw = result.stdout[result.stdout.rfind('\n{') + 1:] if '\n{' in result.stdout else result.stdout
    data = json.loads(raw)
    return dict(
        data,
        selected_regions=data['regions'],
        protein_aa=data['protein_length_aa'],
        included_outputs_byte_verified=data['mrna_files_sha256_checked'],
        hash_only_native_outputs=0,
    )


def reproduce_design4(repo, out=None):
    """Replay Design #4 selection and PopRNA encoding into a fresh output directory."""
    require_assertions('Lead reproduction')
    repo = Path(repo).resolve()
    if out is None:
        with tempfile.TemporaryDirectory(prefix='yash-design4-replay-') as temp:
            result = reproduce_design4(repo, Path(temp) / 'replay')
            result['output'] = None
            return result
    out = Path(out).resolve()
    if out.exists():
        raise ValueError('Choose a fresh output directory: ' + str(out))
    result = subprocess.run(
        [sys.executable, str(repo / 'designs/design-4/run.py'), '--replay', '--output', str(out)],
        cwd=repo, capture_output=True, text=True, env=child_env(),
    )
    if result.returncode:
        raise ValueError('Design #4 replay failed:\n' + result.stdout[-3000:] + result.stderr[-3000:])
    verified = verify_design4(repo)
    return dict(
        verified,
        name='design-4',
        selected_regions=verified['regions'],
        protein_length_aa=verified['protein_length_aa'],
        all_solver_phases_optimal=True,
        output=str(out),
        rna_length_nt=None,
    )


def verify(repo):
    """Check recorded bytes without optimization, inference or network access."""
    require_assertions('Lead verification')
    result = subprocess.run(
        [sys.executable, str(Path(repo) / 'designs/design-3/verify_results.py')],
        cwd=repo, capture_output=True, text=True, env=child_env(),
    )
    if result.returncode:
        raise ValueError('Design #3 verification failed:\n' + result.stdout + result.stderr)
    return json.loads(result.stdout)


def reproduce(repo, out=None):
    """Replay a fixed design; independent designs belong in their own workspace."""
    require_assertions('Lead reproduction')
    repo = Path(repo).resolve()
    if out is None:
        with tempfile.TemporaryDirectory(prefix='yash-design3-replay-') as temp:
            result = reproduce(repo, Path(temp) / 'replay')
            result['output'] = None
            return result
    out = Path(out).resolve()
    if out.exists():
        raise ValueError('Choose a fresh output directory: ' + str(out))
    result = subprocess.run(
        [sys.executable, str(repo / 'designs/design-3/replay.py'), '--output', str(out)],
        cwd=repo, capture_output=True, text=True, env=child_env(),
    )
    if result.returncode:
        raise ValueError('Design #3 replay failed:\n' + result.stdout[-3000:] + result.stderr[-3000:])
    receipt = json.loads((out / 'replay.json').read_text())
    return dict(
        receipt, name='design-3', selected_regions=receipt['regions'],
        protein_length_aa=receipt['protein_length_aa'],
        all_solver_phases_optimal=receipt['all_solver_phases_optimal'],
        output=str(out), rna_length_nt=None,
    )
