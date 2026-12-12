"""Synthetic evidence-guard tests. No R, native fitting or public data required."""
import copy
import json
from pathlib import Path
import unittest

from check_gam_backend import GROUPS, compare, comparison, counts, signature


class RecordedBackendTests(unittest.TestCase):
    def test_optional_results_share_the_pinned_inputs_and_release_binary(self):
        here = Path(__file__).resolve().parent
        matrix = json.loads((here.parents[1]/'docs/figures/minionqc-comparison/discrepancies.json')
                            .read_text())['compatibility']
        def evidence(key):
            return json.loads((here.parents[1]/matrix['evidence_registry'][key]['path']).read_text())

        suite, cli = evidence('openblas'), evidence('combined_cli')
        original = json.loads((here/'revalidation-summary.json').read_text())
        self.assertEqual(suite['reference_commit'], original['reference_commit'])
        self.assertEqual(suite['reference_versions'], original['reference_versions'])
        self.assertEqual(suite['groups']['checks']['before']['statuses'], original['status_counts'])
        self.assertEqual(suite['completed_cases'], 18)
        self.assertEqual(sum(suite['gam_models'].values()), 32)
        self.assertEqual(suite['unchanged_non_fit_checks'], 92299)
        for group in GROUPS:
            records = suite['groups'][group]
            self.assertEqual(records['before']['total'], records['after']['total'])
            self.assertEqual(records['after']['failures'], 0)
            self.assertEqual(records['after']['unverified'], 0)
        self.assertEqual(suite['native_binary_sha256'], cli['binary_sha256'])
        self.assertEqual(suite['openblas_config'], cli['openblas_config'])
        self.assertEqual(suite['comparison_sha256'], cli['comparison_sha256'])
        self.assertEqual(suite['reference_capture_sha256']['combined'], cli['reference_capture_sha256'])
        self.assertEqual(cli['native_run_groups'], 8)
        self.assertEqual(cli['pooled']['total_records'], 608208)
        self.assertEqual(cli['file_scope']['fitted_points'], 1280)
        for statuses in cli['file_scope']['original_r_checks'].values():
            self.assertEqual(sum(statuses.values()), 6646)
            self.assertEqual(set(statuses), {'exact_match', 'rounding_tolerance'})
        for issue in ('8', '12'):
            record = matrix['issue_acceptance'][issue]
            self.assertFalse(record['contract_change'])
            self.assertEqual(record['strict_gate'], 'passed_pinned_openblas')


class BackendEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.provenance = [dict(name='combined', inputs=[{'sha256': 'a' * 64}],
                                qscore_cutoff=7, excluded_controls=0, reference_executed=True,
                                reference_completed=True, reference_returncode=0)]
        fit = 'fit.combinedQC.length_by_hour.source_001.All reads'
        case = dict(self.provenance[0], reference_capture_sha256='b' * 64, checks=[
            comparison('yield', 1, 1),
            comparison('fit.source_001.q_by_hour.All reads.method', 'loess', 'loess'),
            comparison('fit.source_001.q_by_hour.All reads.0.fitted', 2, 2, 1e-6, 1e-6),
            comparison(fit + '.method', 'gam', 'gam'),
            comparison(fit + '.0.fitted', 3, 4, 1e-6, 1e-6)],
            gam_diagnostics=[comparison('gam.penalty', 2, 3, 1e-12, 1e-10)],
            loess_diagnostics=[comparison('loess.trace', 2, 2, 1e-6, 1e-6)])
        self.old = dict(reference_commit='pinned', source_sha256='source',
                        reference_environment={'mgcv': '1.9.1'}, cases=[case],
                        poregauge_binary_sha256='c' * 64)
        self.old['status_counts'] = counts(self.old, 'checks')['statuses']
        self.frozen = dict(reference_commit='pinned', reference_source_sha256='source',
                           reference_versions={'mgcv': '1.9.1'}, status_counts=self.old['status_counts'],
                           cases={'combined': {key: signature(case[key]) for key in GROUPS}})
        self.new = copy.deepcopy(self.old)
        self.new['gam_backend'] = 'openblas'
        self.new['openblas_config'] = 'OpenBLAS synthetic'
        self.case = self.new['cases'][0]
        self.case['checks'][-1] = comparison(fit + '.0.fitted', 3, 3.000001, 1e-6, 1e-6)
        self.case['gam_diagnostics'][0] = comparison('gam.penalty', 2, 2, 1e-12, 1e-10)
        self.new['status_counts'] = counts(self.new, 'checks')['statuses']

    def check(self):
        return compare(self.old, self.new, self.frozen, self.provenance)

    def test_both_primary_and_intermediate_failures_must_be_resolved(self):
        result = self.check()
        for group in ('checks', 'gam_diagnostics'):
            self.assertEqual(result['groups'][group]['before']['failures'], 1)
            self.assertEqual(result['groups'][group]['after']['failures'], 0)
        self.assertAlmostEqual(result['maximum_gam_absolute_errors']['combined']
                               ['length_by_hour']['fitted'], 1e-6)
        self.case['gam_diagnostics'] = self.old['cases'][0]['gam_diagnostics']
        with self.assertRaises(AssertionError):
            self.check()

    def test_targets_statuses_and_tolerances_cannot_be_rewritten(self):
        row = self.case['checks'][-1]
        for key, value in [('reference', 3.000001), ('tolerance', {'absolute': 1, 'relative': 1}),
                           ('poregauge', 4), ('poregauge', float('nan')), ('absolute_difference', 0),
                           ('status', 'not_yet_verified'), ('status', 'exact_match')]:
            with self.subTest(key=key, value=value), self.assertRaises(AssertionError):
                self.case['checks'][-1] = dict(row, **{key: value})
                self.check()

    def test_nonfit_loess_order_and_coverage_are_frozen(self):
        for group, index in [('checks', 0), ('checks', 2), ('loess_diagnostics', 0)]:
            row = self.case[group][index]
            with self.subTest(group=group, index=index), self.assertRaises(AssertionError):
                self.case[group][index] = dict(row, poregauge=2.0000001)
                self.check()
            self.case[group][index] = row
        self.case['checks'].reverse()
        with self.assertRaises(AssertionError):
            self.check()
        self.new['cases'].clear()
        with self.assertRaises(AssertionError):
            self.check()

    def test_wrong_backend_versions_inputs_and_incomplete_execution_fail(self):
        for record, key, value in [(self.new, 'gam_backend', 'canonical'),
                                   (self.new, 'openblas_config', 'OpenBLAS USE64BITINT'),
                                   (self.new['reference_environment'], 'mgcv', 'other'),
                                   (self.case, 'inputs', []), (self.case, 'reference_completed', False),
                                   (self.new, 'status_counts', {})]:
            previous = record[key]
            with self.subTest(key=key), self.assertRaises(AssertionError):
                record[key] = value
                self.check()
            record[key] = previous
        self.old['cases'][0]['gam_diagnostics'].clear()
        with self.assertRaises(AssertionError):
            self.check()
