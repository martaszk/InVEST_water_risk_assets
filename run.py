"""Run the InVEST water risk pipeline from the input files to the results.

Usage::

    python run.py                                 all services, all steps; results in results/<YYYY-MM-DD_HH-MM>/
    python run.py --service quickflow             one service (water_provision, quickflow, runoff_retention,
                                                  avoided_erosion) or 'all'
    python run.py --steps 3-7                     only these steps (e.g. 1,2 or 3-7); default all (0 = avoided erosion only)
    python run.py --zonal-from FOLDER             reuse the zonal tables of step 02 found in FOLDER (step 02 takes
                                                  hours); without it step 02 is computed
    python run.py --risk-stages bcd               stages of steps 5 and 6 (risk classes and their sensitivity, all
                                                  services): a landscapes (slow), b scores, c roll-ups, d figures
    python run.py --into FOLDER                   continue in an existing run folder instead of making a new one
    python run.py --no-validate                   skip the checks of validate.py
    python run.py --set NAME=VALUE                override a value of consts.py for this run (repeatable)
    python run.py --set DICT.KEY=VALUE            override one entry of a dict of consts.py, e.g.
                                                  --set CLASS_SCHEMES.A="{'pcts': [20, 50, 80], 'first_score': 1,
                                                  'label': 'A'}"
    python run.py --tag NAME                      append _NAME to the name of the run folder

VALUE is read as a Python literal (1.2, None, False, {'a': 1}, 'A'); anything else is taken as text, so
``--set MAIN_SCHEME=B`` works as well. Each run folder holds one folder per service and
``run_settings.yaml`` (every value of consts.py, the overrides, the git commit, package versions, checks).
The exit code is 1 when a hard check of validate.py fails.
"""
import argparse
import ast
import datetime
import platform
import subprocess
import sys
import time
from importlib import metadata
from pathlib import Path

import yaml

import consts
import step_00_fill_sealed
import step_01_distribution
import step_02_zonal_stats
import step_03_gva_employment
import step_04_maps
import step_05_risk_classes
import step_06_sensitivity
import step_07_article_figures
import utils
import validate

# (step number, module, name) of the steps that run once per service; steps 5 (risk classes), 6 (their sensitivity
# to the spatial unit, with consts.RUN_SENSITIVITY) and 7 (figures of the article, with consts.RUN_ARTICLE_FIGURES)
# run once for all services
RISK_STEP = 5
SENSITIVITY_STEP = 6
ARTICLE_STEP = 7
STEPS = [
    (0, step_00_fill_sealed, 'fill sealed surfaces (avoided erosion only)'),
    (1, step_01_distribution, 'pixel distribution'),
    (2, step_02_zonal_stats, 'zonal statistics'),
    (3, step_03_gva_employment, 'GVA and employment of the assets'),
    (4, step_04_maps, 'maps'),
]


def parse_steps(text):
    """Read a list of steps such as '1,2' or '3-7'.

    Args:
        text: Steps on the command line, or None.

    Returns:
        Set of step numbers (all steps when text is None).
    """
    if text is None:
        return {number for number, _, _ in STEPS} | {RISK_STEP, SENSITIVITY_STEP, ARTICLE_STEP}
    steps = set()
    for part in text.split(','):
        first, _, last = part.partition('-')
        steps.update(range(int(first), int(last or first) + 1))
    return steps


def parse_args():
    """Read the command line.

    Returns:
        argparse Namespace with service, steps, zonal_from, no_validate, set and tag.
    """
    parser = argparse.ArgumentParser(description='Run the InVEST water risk pipeline.')
    parser.add_argument('--service', default='all', help="service to run, or 'all'")
    parser.add_argument('--steps', help='steps to run, e.g. 1,2 or 3-7 (default all)')
    parser.add_argument('--zonal-from', dest='zonal_from', metavar='FOLDER',
                        help='reuse the zonal tables of step 02 found in this folder')
    parser.add_argument('--risk-stages', default='abcd', help='stages of steps 5 and 6 to run: a landscapes (slow), '
                                                              'b scores, '
                                                              'c roll-ups, d figures (default abcd)')
    parser.add_argument('--into', metavar='FOLDER', help='write into this existing run folder')
    parser.add_argument('--no-validate', action='store_true', help='skip the checks of validate.py')
    parser.add_argument('--set', action='append', default=[], metavar='NAME=VALUE',
                        help='override a value of consts.py for this run; NAME.KEY=VALUE for one dict entry')
    parser.add_argument('--tag', help='text appended to the name of the run folder')
    return parser.parse_args()


def parse_value(text):
    """Read an override value as a Python literal, or as text if it is not one."""
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError):
        return text


def same_form(current, value):
    """Give an override the type of the value it replaces where the two differ only in form."""
    if isinstance(current, Path) and isinstance(value, str):
        return Path(value)
    if isinstance(current, tuple) and isinstance(value, list):
        return tuple(value)
    return value


def apply_override(assignment):
    """Apply one ``--set`` to consts.py for this run.

    Args:
        assignment: 'NAME=VALUE', or 'NAME.KEY=VALUE' for one entry of a dict.

    Returns:
        Tuple (name as written, value).
    """
    name, separator, text = assignment.partition('=')
    if not separator:
        raise SystemExit(f'ERROR: --set needs NAME=VALUE, got {assignment!r}')
    name = name.strip()
    value = parse_value(text.strip())
    head, _, key = name.partition('.')
    if not hasattr(consts, head):
        raise SystemExit(f'ERROR: --set {name}: consts.py has no {head}')
    if key:
        target = getattr(consts, head)
        if not isinstance(target, dict) or key not in target:
            raise SystemExit(f'ERROR: --set {name}: {head} is not a dict with the key {key!r}')
        target[key] = same_form(target[key], value)
        return name, target[key]
    setattr(consts, head, same_form(getattr(consts, head), value))
    return name, getattr(consts, head)


def plain(value):
    """Return a value in a form that YAML can write (paths as text, tuples and sets as lists)."""
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [plain(v) for v in value]
    if isinstance(value, Path):
        return str(value)
    return value


def settings_snapshot():
    """Return every value of consts.py in a form that YAML can write."""
    return {name: plain(value) for name, value in vars(consts).items()
            if name.isupper() and not name.startswith('_')}


def git_state():
    """Return the current git commit and whether files have uncommitted changes (None if not a repository)."""
    try:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True, check=True,
                                cwd=consts.ROOT).stdout.strip()
        dirty = bool(subprocess.run(['git', 'status', '--porcelain'], capture_output=True, text=True, check=True,
                                    cwd=consts.ROOT).stdout.strip())
        return commit, dirty
    except (OSError, subprocess.CalledProcessError):
        return None, None


def package_versions():
    """Return the versions of the packages the pipeline uses."""
    packages = ['numpy', 'pandas', 'geopandas', 'rasterio', 'rasterstats', 'shapely', 'pyproj', 'matplotlib',
                'openpyxl', 'PyYAML', 'cmcrameri']
    versions = {}
    for package in packages:
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = None
    return versions


def main():
    """Run the selected services and steps and write ``run_settings.yaml``."""
    args = parse_args()
    overrides = dict(apply_override(a) for a in args.set)
    services = list(consts.SERVICES) if args.service == 'all' else [args.service]
    steps = parse_steps(args.steps)
    stamp = datetime.datetime.now().strftime('%Y-%m-%d_%H-%M') + (f'_{args.tag}' if args.tag else '')
    run_dir = Path(args.into) if args.into else Path(consts.RESULTS_DIR) / stamp
    run_dir.mkdir(parents=True, exist_ok=True)
    commit, dirty = git_state()
    info = {'folder': str(run_dir), 'started': datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
            'command': 'python ' + ' '.join(sys.argv), 'overrides': plain(overrides), 'services': services,
            'steps': sorted(steps), 'risk_stages': args.risk_stages, 'zonal_from': args.zonal_from, 'git_commit': commit,
            'git_uncommitted_changes': dirty, 'python': platform.python_version(), 'platform': platform.platform(),
            'packages': package_versions(), 'status': 'running'}

    def write_settings():
        with open(run_dir / 'run_settings.yaml', 'w', encoding='utf-8') as handle:
            yaml.safe_dump({'run': info, 'settings': settings_snapshot()}, handle, sort_keys=False,
                           allow_unicode=True)

    write_settings()
    start = time.time()
    try:
        for name in services:
            svc = utils.Service(name, run_dir)
            for number, module, label in STEPS:
                if number not in steps or (number == 0 and name != 'avoided_erosion'):
                    continue
                print(f'\n##### {name}: step {number:02d} {label}')
                if number == 2:
                    module.run(svc, zonal_from=args.zonal_from)
                else:
                    module.run(svc)
        if RISK_STEP in steps:
            print(f'\n##### all services: step {RISK_STEP:02d} risk classes')
            step_05_risk_classes.run(run_dir, args.risk_stages)
        if SENSITIVITY_STEP in steps and consts.RUN_SENSITIVITY:
            print(f'\n##### all services: step {SENSITIVITY_STEP:02d} sensitivity of the risk classes to the unit')
            step_06_sensitivity.run(run_dir, args.risk_stages)
        if ARTICLE_STEP in steps and consts.RUN_ARTICLE_FIGURES:
            print(f'\n##### all services: step {ARTICLE_STEP:02d} figures of the article')
            step_07_article_figures.run(run_dir)
        if not args.no_validate:
            print('\n##### checks (validate.py)')
            failures, flags = validate.run_checks(run_dir, services)
            info['checks'] = {'hard_failures': failures, 'flags': flags}
        info['status'] = 'finished'
    except BaseException:
        info['status'] = 'failed'
        raise
    finally:
        info['finished'] = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        info['duration_s'] = round(time.time() - start, 1)
        write_settings()
    print(f'\nResults: {run_dir}')
    checks = info.get('checks')
    sys.exit(1 if checks and checks['hard_failures'] else 0)


if __name__ == '__main__':
    main()
