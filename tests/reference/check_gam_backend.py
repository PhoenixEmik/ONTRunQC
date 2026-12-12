#!/usr/bin/env python3
"""Compare an OpenBLAS run to the frozen native checks without changing R targets."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re
import sys

from check_revalidation import signature, verify

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from minionqc_differential import comparison, digest


GROUPS = ('checks', 'gam_diagnostics', 'loess_diagnostics')
FIELDS = ('fitted', 'standard_error', 'lower', 'upper')
FAILURE = 'suspected_poregauge_defect'


def counts(report, group):
    statuses = Counter(row['status'] for case in report['cases'] for row in case[group])
    return dict(total=sum(statuses.values()), failures=statuses[FAILURE],
                unverified=statuses['not_yet_verified'], statuses=dict(statuses))


def compare(baseline, candidate, frozen, provenance):
    if not __debug__:
        raise RuntimeError('Evidence checks require Python assertions')
    verify(baseline, frozen)
    assert baseline.get('gam_backend', 'canonical') == 'canonical'
    assert candidate['gam_backend'] == 'openblas', 'Expected an OpenBLAS comparison'
    config = candidate['openblas_config']
    assert config.startswith('OpenBLAS ') and 'USE64BITINT' not in config
    assert re.fullmatch('[0-9a-f]{64}', candidate['poregauge_binary_sha256']), 'Missing binary hash'
    assert candidate['reference_commit'] == baseline['reference_commit']
    assert candidate['source_sha256'] == baseline['source_sha256']
    for key, version in frozen['reference_versions'].items():
        assert candidate['reference_environment'][key] == version, key
    assert len(baseline['cases']) == len(candidate['cases']) == len(provenance) == len(frozen['cases'])
    maxima = {}
    gam_models = {}
    captures = {}
    unchanged = Counter()
    for old, new, pinned in zip(baseline['cases'], candidate['cases'], provenance):
        name = pinned['name']
        for key in ('name', 'inputs', 'qscore_cutoff', 'excluded_controls',
                    'reference_executed', 'reference_completed', 'reference_returncode'):
            assert old[key] == new[key] == pinned[key], f'{name}: changed {key}'
        captures[name] = new['reference_capture_sha256']
        assert re.fullmatch('[0-9a-f]{64}', captures[name]), f'{name}: missing capture hash'
        gam = {r['metric'].removesuffix('.method') for r in old['checks']
               if r['metric'].endswith('.method') and r['reference'] == 'gam'}
        if gam:
            gam_models[name] = len(gam)
        for group in GROUPS:
            assert len(old[group]) == len(new[group]), f'{name}/{group}: changed count'
            for before, after in zip(old[group], new[group]):
                metric = before['metric']
                label = f'{name}/{metric}'
                parts = metric.rsplit('.', 2)
                point = group == 'checks' and parts[0] in gam and parts[-1] in FIELDS
                if not point and group != 'gam_diagnostics':
                    # Includes every LOESS check, GAM method, grid, knots and cohort.
                    assert before == after, f'{label}: unexpected change'
                    category = 'fit_metadata_and_loess' if metric.startswith('fit.') else group
                    unchanged[category] += 1
                    continue
                # Recompute using the historical target and tolerance. A changed
                # classification, fabricated zero error or looser bound must fail.
                value = after['poregauge']
                assert type(value) in (float, int) and math.isfinite(value), label
                tol = before['tolerance']
                expected = comparison(metric, before['reference'], value,
                                      tol['absolute'], tol['relative'])
                assert expected == after, f'{label}: changed target, tolerance, order or result'
                assert after['status'] in ('exact_match', 'rounding_tolerance'), label
                if point:
                    family = metric.split('.')[2]
                    errors = maxima.setdefault(name, {}).setdefault(family, {})
                    field = parts[-1]
                    errors[field] = max(errors.get(field, 0), after['absolute_difference'])

    groups = {}
    for group in GROUPS:
        before, after = counts(baseline, group), counts(candidate, group)
        assert after['failures'] == after['unverified'] == 0, group
        if group == 'checks':
            assert candidate['status_counts'] == after['statuses'], 'Incorrect status counts'
        groups[group] = dict(before=before, after=after)
    return dict(gam_backend='openblas', openblas_config=config,
                reference_commit=baseline['reference_commit'],
                reference_source_sha256=baseline['source_sha256'],
                reference_versions=frozen['reference_versions'], completed_cases=len(captures),
                reference_capture_sha256=captures, inputs_sha256=signature([p['inputs'] for p in provenance]),
                native_binary_sha256=candidate['poregauge_binary_sha256'], groups=groups,
                unchanged_non_fit_checks=unchanged['checks'],
                unchanged_fit_metadata_and_loess=unchanged['fit_metadata_and_loess'],
                gam_models=gam_models, maximum_gam_absolute_errors=maxima)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    frozen = json.loads((HERE/'revalidation-summary.json').read_text())
    provenance = json.loads((HERE/'signoff-summary.json').read_text())['strict_reference']['case_provenance']
    assert len(provenance) == 18 and any(p['name'] == 'combined' for p in provenance)
    candidate = json.loads(args.candidate.read_text())
    result = compare(json.loads(args.baseline.read_text()), candidate, frozen, provenance)
    for name, sha256 in result['reference_capture_sha256'].items():
        assert digest(args.candidate.parent/name/'capture.json') == sha256, name
    result['check_signatures'] = {
        group: signature([signature(c[group]) for c in candidate['cases']]) for group in GROUPS
    }
    result.update(baseline_sha256=digest(args.baseline), comparison_sha256=digest(args.candidate))
    summary = json.dumps(result, indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(summary)
    else:
        print(summary, end='')


if __name__ == '__main__':
    main()
