#!/usr/bin/env python3
"""Verify production CLI trends against a completed public combined R comparison."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from minionqc_differential import digest, fitted_comparisons
from minionqc_reference import check_metrics, observations


def without_run_id(source, target):
    # R groups by parent directory. Remove just the identity column on a
    # temporary copy so the production CLI uses its unidentified-source path.
    with source.open('rb') as reader, target.open('xb') as writer:
        header = reader.readline().split(b'\t')
        index = header.index(b'run_id')
        del header[index]
        writer.write(b'\t'.join(header))
        for line in reader:
            fields = line.split(b'\t', index + 1)
            del fields[index]
            writer.write(b'\t'.join(fields))
    return target


def analyze(binary, paths, output, only=False):
    command = [binary, 'analyze', *paths, '--split-runs', '--yaml', '--muxes', '8',
               '--minionqc-trends', '--minionqc-gam-backend', 'openblas', '-q', '7', '-o', output]
    if only:
        command.append('--combined-only')
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    report = json.loads((output/'combined/report.json').read_text())
    assert report['presentation']['mux_interval_hours'] == 8
    if only:
        assert not (output/'runs').exists()
    else:
        for run in report['collection']['runs']:
            individual = output/'runs'/run['source']['source_id']/'report.json'
            single = json.loads(individual.read_text())
            assert single['fitted_trends'] == run['fitted_trends']
            assert single['presentation']['mux_interval_hours'] == 8
    return report


def compare_models(cli, probe, differences, maxima):
    # Debug probe and optimized CLI can differ at the last bit. Check all
    # metadata and grids exactly, then test each build directly against R.
    for context in ('single', 'combined'):
        assert len(cli[context]) == 4
        for a, b in zip(cli[context], probe[context], strict=True):
            assert len(a['points']) == 80
            assert dict(a, points=None) == dict(b, points=None)
            for x, y in zip(a['points'], b['points'], strict=True):
                assert x['hours'] == y['hours']
                for field in ('value', 'standard_error', 'lower', 'upper'):
                    delta = abs(x[field] - y[field])
                    differences[field] += int(delta != 0)
                    maxima[field] = max(maxima[field], delta)
    assert dict(cli, single=None, combined=None) == dict(probe, single=None, combined=None)


def verify(paired, binary, work):
    comparison = json.loads((paired/'comparison.json').read_text())
    frozen = json.loads((HERE/'revalidation-summary.json').read_text())
    assert comparison['reference_commit'] == frozen['reference_commit']
    assert comparison['source_sha256'] == frozen['reference_source_sha256']
    for key, version in frozen['reference_versions'].items():
        assert comparison['reference_environment'][key] == version, key
    assert comparison.get('gam_backend') == 'openblas', 'Expected an OpenBLAS paired run'
    config = comparison['openblas_config']
    assert comparison['poregauge_binary_sha256'] == digest(binary), 'Binary differs from paired run'
    case, = [c for c in comparison['cases'] if c['name'] == 'combined']
    pinned = json.loads((HERE/'signoff-summary.json').read_text())['strict_reference']
    public = next(c for c in pinned['case_provenance'] if c['name'] == 'combined')
    directory = paired/'combined'
    paths = sorted((directory/'inputs').glob('source_*/sequencing_summary.txt'))
    assert case['inputs'] == public['inputs'] == [
        dict(sha256=digest(p), bytes=p.stat().st_size) for p in paths]
    assert case['reference_executed'] and case['reference_completed'] and case['reference_returncode'] == 0
    assert case['qscore_cutoff'] == 7
    capture_sha256 = digest(directory/'capture.json')
    assert capture_sha256 == case['reference_capture_sha256']
    expected = [row for row in case['checks'] if row['metric'].startswith('fit.')]
    del comparison, case

    # First verify normal run-ID grouping on untouched public inputs.
    native = analyze(binary, paths, work/'native')
    runs = native['collection']['runs']
    rows, excluded = observations(paths)
    assert excluded == 0 and len(runs) == 8
    assert all(r['fitted_trends']['openblas_config'] == config for r in runs)
    assert {r['run_id']: r['metrics']['total_records'] for r in runs} == Counter(r[3] for r in rows)
    check_metrics(native, rows, 7)
    del rows
    analyze(binary, paths, work/'only', only=True)
    hashes = {}
    for name in ('report.json', 'report.html', 'summary.yaml'):
        hashes[name] = digest(work/'native/combined'/name)
        assert hashes[name] == digest(work/'only/combined'/name), name

    # Then compare whole fitted models, including all pointwise uncertainty.
    copies = [without_run_id(p, work/(p.parent.name + '.tsv')) for p in paths]
    aligned = analyze(binary, copies, work/'aligned')
    probe = json.loads((directory/'source-population.json').read_text())
    sources, differences, maxima = [], Counter(), Counter()
    for path, run, source in zip(paths, aligned['collection']['runs'], probe['reference_sources'], strict=True):
        assert run['run_id'] is None and run['source']['grouping'] == 'unidentified_source'
        assert run['fitted_trends']['openblas_config'] == config
        assert source['source_id'] == path.parent.name
        compare_models(run['fitted_trends'], source['fitted_trends'], differences, maxima)
        sources.append(dict(source_id=source['source_id'], fitted_trends=run['fitted_trends']))
    reference = json.loads((directory/'capture.json').read_text())
    assert fitted_comparisons(reference, probe) == expected, 'Probe differs from paired comparison'
    checks = fitted_comparisons(reference, dict(reference_sources=sources))
    for check, paired_check in zip(checks, expected, strict=True):
        for key in ('metric', 'reference', 'tolerance'):
            assert check[key] == paired_check[key]
    points = sum(c['metric'].endswith('.fitted') for c in checks)
    assert points == 2 * 2 * 2 * 2 * 80  # sources × contexts × metrics × populations × grid
    statuses = {name: Counter(c['status'] for c in rows)
                for name, rows in [('cli', checks), ('probe', expected)]}
    for counts in statuses.values():
        assert counts.keys() <= {'exact_match', 'rounding_tolerance'}, counts
    errors = {family: {field: max(c['absolute_difference'] for c in checks
                                  if family in c['metric'] and c['metric'].endswith('.' + field))
                       for field in ('fitted', 'standard_error', 'lower', 'upper')}
              for family in ('length_by_hour', 'q_by_hour')}
    return dict(binary_sha256=digest(binary), comparison_sha256=digest(paired/'comparison.json'),
                openblas_config=config, reference_capture_sha256=capture_sha256, inputs=public['inputs'],
                native_run_groups=len(runs), pooled=native['metrics'], combined_only_sha256=hashes,
                file_scope=dict(omitted_column='run_id', sources=len(sources),
                                fitted_points=points, original_r_checks=statuses, cli_r_max_abs=errors,
                                cli_probe_unequal=differences, cli_probe_max_abs=maxima))


def main():
    if not __debug__:
        raise RuntimeError('Evidence checks require Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paired', type=Path)
    parser.add_argument('--binary', type=Path, default=Path('target/release/ontrunqc'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix='ontrunqc-combined-') as directory:
        summary = verify(args.paired, args.binary.resolve(), Path(directory))
    result = json.dumps(summary, indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end='')


if __name__ == '__main__':
    main()
