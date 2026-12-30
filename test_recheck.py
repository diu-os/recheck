#!/usr/bin/env python3
"""Tests of recheck.py. Standard library only: python3 -I tools/recheck/test_recheck.py -v

Honest fixtures must exit 0. Every damaged copy must exit 1 and name the digest
that no longer matches. Input the script cannot judge must exit 2.
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)  # -I leaves the script's own directory out
import recheck  # noqa: E402

SCRIPT = os.path.join(HERE, 'recheck.py')
FIXTURES = os.path.join(HERE, 'fixtures')
PROD = 'rm_prod_3a0c98e9'
HUDSON = 'rm_hudson_bay_local'
SIR = 'sir_local'
SIR_NOISE = 'sir_noise_local'
PROD_HASH = '624541ff9928ad962d387a6531cafc21ac19e187dff1fc9c5e1509abc57dd3ec'


def paths(fixture):
    return (os.path.join(FIXTURES, fixture, 'manifest.json'),
            os.path.join(FIXTURES, fixture, 'timeseries.csv'))


def run(*args):
    p = subprocess.run([sys.executable, '-I', SCRIPT] + list(args),
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
    return p.returncode, p.stdout.decode('utf-8'), p.stderr.decode('utf-8')


def reseal(s):
    """Recompute every digest that covers the evidence, as a careful forger would."""
    attempt = s['spine']['attempts'][0]
    attempt['evidence_digest'] = recheck.digest(attempt['evidence'])
    s['run']['evidence_digest'] = attempt['evidence_digest']
    s['evidence']['evidence_digest'] = recheck.digest(
        recheck.export_evidence(s['run']['id'], s['spine']['attempts']))


def forge_r_squared(s, value):
    """The same false R-squared everywhere the manifest states it."""
    attempt = s['spine']['attempts'][0]
    for holder in (attempt, attempt['evidence']):
        holder['measurements']['fit']['r_squared'] = value
    s['run']['fit']['r_squared'] = value


def forge_outcome(s, value):
    attempt = s['spine']['attempts'][0]
    for holder in (s['spine'], attempt, attempt['evidence']):
        holder['criterion_outcome'] = value


class Recheck(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name

    def damaged(self, fixture, edit=None, edit_csv=None):
        """A copy of the fixture with `edit(system)` / `edit_csv(text)` applied."""
        manifest, csv = paths(fixture)
        if edit:
            with open(manifest, encoding='utf-8') as f:
                doc = json.load(f)
            edit(doc.get('sealed_manifest', doc)['system'])
            manifest = os.path.join(self.tmp, 'manifest.json')
            with open(manifest, 'w', encoding='utf-8') as f:
                json.dump(doc, f)
        if edit_csv:
            with open(csv, encoding='utf-8') as f:
                text = f.read()
            changed = edit_csv(text)
            self.assertNotEqual(changed, text)
            csv = os.path.join(self.tmp, 'timeseries.csv')
            with open(csv, 'w', encoding='utf-8') as f:
                f.write(changed)
        return manifest, csv

    def assert_result(self, got, code, *names):
        """Exit code, and the RESULT line names exactly these digests."""
        rc, out, err = got
        self.assertEqual(rc, code, out + err)
        if code == 1:
            line = [l for l in out.splitlines() if l.startswith('RESULT:')][0]
            for name in names:
                self.assertIn(name, line)
        return out

    # -- honest exports ------------------------------------------------------

    def test_honest_fixtures(self):
        for fixture, digests in ((PROD, 5), (HUDSON, 5), (SIR, 3)):
            with self.subTest(fixture):
                out = self.assert_result(run(*paths(fixture)), 0)
                self.assertIn('Independent digests : %d of %d match' % (digests, digests), out)
                self.assertIn('[from export (system.reexecution)]', out)
                self.assertIn('What this script does not check', out)
                self.assertEqual(out, out.encode('ascii', 'replace').decode())
                self.assertIn('--reexecute', out.split('What this script does not check')[1])

    def test_digests_are_printed_in_full(self):
        out = self.assert_result(run(*paths(PROD)), 0)
        self.assertEqual(out.count(PROD_HASH), 2)  # computed and recorded
        self.assertEqual(len(re.findall(r'^ +computed [0-9a-f]{64}$', out, re.M)), 5)
        self.assertEqual(len(re.findall(r'^ +recorded [0-9a-f]{64}$', out, re.M)), 5)

    def test_gene_defaults_are_named(self):
        # The SIR run was sent with beta and gamma only; S0 and I0 are gene defaults.
        out = self.assert_result(run(*paths(SIR)), 0)
        self.assertIn('S0 = 0.99', out)
        self.assertIn('I0 = 0.01', out)

    def test_dt_steps_fallback_is_named(self):
        m, c = self.damaged(PROD, lambda s: s.pop('reexecution'))
        out = self.assert_result(run(m, c), 0)
        self.assertIn('[fallback: RM_DT, RM_STEPS in apps/api-gateway/src/routes/rm.rs]', out)

    # -- where the bar comes from (D-145) ------------------------------------

    def with_source(self, declared_by, source):
        """The production export as DIU OS writes it since manifest version 3."""
        manifest, csv = paths(PROD)
        with open(manifest, encoding='utf-8') as f:
            doc = json.load(f)
        sealed = doc.get('sealed_manifest', doc)
        sealed['manifest_version'] = '3'
        sealed['system']['spine'].update(declared_by=declared_by, criterion_source=source)
        manifest = os.path.join(self.tmp, 'v3.json')
        with open(manifest, 'w', encoding='utf-8') as f:
            json.dump(doc, f)
        return manifest, csv

    def test_published_bar_is_named_for_a_check_by_hand(self):
        source = {'crate': 'diu-kernel', 'version': '0.5.1', 'constant': 'bars::R2_ACCEPTANCE'}
        out = self.assert_result(run(*self.with_source('server', source)), 0)
        self.assertIn('criterion bar 0.5 = diu-kernel 0.5.1 bars::R2_ACCEPTANCE; '
                      'check the publication date on crates.io', out)
        self.assertIn('https://crates.io/crates/diu-kernel/0.5.1', out)
        self.assertIn('2026-12-17T07:23:43.952969Z', out)  # run.created_at, to compare with
        # The script has no network: it must not call this a match.
        self.assertIn('Independent digests : 5 of 5 match', out)
        self.assertNotRegex(out, r'\[MATCH\].*criterion bar')

    def test_bar_without_a_source_is_said_so(self):
        old = self.assert_result(run(*paths(PROD)), 0)
        self.assertIn('criterion bar: not checked: export predates PREREG-1b', old)
        self.assertIn('set in the server code before this run (not provable from the export)', old)
        # Exported after PREREG-1b, but run before it.
        late = self.assert_result(run(*self.with_source('server', None)), 0)
        self.assertIn('criterion bar: not checked: run predates PREREG-1b', late)
        author = self.assert_result(run(*self.with_source('author', None)), 0)
        self.assertIn('criterion bar: not checked: declared by the author', author)
        self.assertNotIn('set in the server code', author)
        none = self.assert_result(run(*paths(SIR)), 0)
        self.assertNotIn('criterion bar', none)

    def test_a_malformed_source_is_not_a_verdict(self):
        for source in ('0.5.1', {'crate': 'diu-kernel'}, {'crate': 1, 'version': [], 'constant': {}}):
            with self.subTest(source):
                self.assert_result(run(*self.with_source('server', source)), 2)

    # -- damaged copies, level 1 ---------------------------------------------

    def test_csv_number(self):
        def edit(text):
            lines = text.split('\n')
            last = lines[1234][-1]
            lines[1234] = lines[1234][:-1] + ('1' if last != '1' else '2')
            return '\n'.join(lines)
        for fixture in (PROD, HUDSON, SIR):
            with self.subTest(fixture):
                m, c = self.damaged(fixture, edit_csv=edit)
                self.assert_result(run(m, c), 1, 'content_hash')

    def test_csv_row_missing(self):
        m, c = self.damaged(PROD, edit_csv=lambda t: t[:t.rstrip('\n').rindex('\n') + 1])
        self.assert_result(run(m, c), 1, 'content_hash')

    def test_parameter(self):
        m, c = self.damaged(PROD, lambda s: s['params'].update(r=170))
        self.assert_result(run(m, c), 1, 'content_hash')

    def test_default_parameter_made_explicit(self):
        m, c = self.damaged(SIR, lambda s: s['params'].update(S0=0.98))
        self.assert_result(run(m, c), 1, 'content_hash')

    def test_dt(self):
        m, c = self.damaged(PROD, lambda s: s['reexecution'].update(dt=0.02))
        self.assert_result(run(m, c), 1, 'content_hash')

    def test_criterion(self):
        m, c = self.damaged(PROD, lambda s: s['spine']['criterion']['all'][0].update(threshold=0.1))
        self.assert_result(run(m, c), 1, 'criterion_digest')

    def test_criterion_removed(self):
        m, c = self.damaged(PROD, lambda s: s['spine'].update(criterion=None))
        self.assert_result(run(m, c), 1, 'criterion_digest')

    def test_dataset_value(self):
        def edit(s):
            s['run']['fit']['dataset']['raw']['data']['hares'][3] = 77.5
        m, c = self.damaged(PROD, edit)
        self.assert_result(run(m, c), 1, 'dataset_digest')

    def test_outcome_inside_evidence(self):
        m, c = self.damaged(
            PROD, lambda s: s['spine']['attempts'][0]['evidence'].update(criterion_outcome='PASS'))
        self.assert_result(run(m, c), 1, 'run evidence_digest 929c47f6-36bd-4c2e-ba51-cfea74414f9d')

    def test_attempt_list(self):
        # The export digest covers the list of attempts: none can be added or hidden.
        def edit(s):
            extra = dict(s['spine']['attempts'][0], id='00000000-0000-0000-0000-000000000000')
            s['spine']['attempts'].append(extra)
        m, c = self.damaged(PROD, edit)
        self.assert_result(run(m, c), 1, 'export evidence_digest')

    def test_headline_copies(self):
        # These fields are copies of hashed ones; no digest covers the copy itself.
        edits = {
            'criterion_outcome': lambda s: s['spine'].update(criterion_outcome='PASS'),
            'r_squared': lambda s: s['run']['fit'].update(r_squared=0.95),
            'engine_ref': lambda s: s.update(engine_ref='diu_simulation_engine@0000000'),
            'measurements': lambda s: s['spine']['attempts'][0]['measurements']['fit'].update(
                converged=0),
            'result_digest': lambda s: s.update(result_digest='0' * 64),
        }
        for name, edit in edits.items():
            with self.subTest(name):
                m, c = self.damaged(PROD, edit)
                self.assert_result(run(m, c), 1, name)

    # -- level 2 ---------------------------------------------------------------

    def test_reexecute_honest(self):
        for fixture in (PROD, HUDSON):
            with self.subTest(fixture):
                out = self.assert_result(run(*paths(fixture), '--reexecute'), 0)
                self.assertIn('50001 of 50001 rows are identical', out)
                self.assertRegex(out, r'Re-execution took \d+\.\d+ s')
        # Re-executed, computed from the CSV, and recorded twice.
        self.assertEqual(run(*paths(PROD), '--reexecute')[1].count(PROD_HASH), 4)

    def test_reexecute_parameter(self):
        m, c = self.damaged(PROD, lambda s: s['params'].update(h=0.0130131616661741))
        self.assert_result(run(m, c, '--reexecute'), 1, 'content_hash (re-executed)')

    def test_reexecute_catches_a_consistent_forgery(self):
        # A forger changes the CSV and recomputes content_hash and every digest that
        # covers it. Level 1 cannot see that; level 2 does.
        m, c = self.damaged(
            PROD, edit_csv=lambda t: t.replace('0.01,41.54805814803251', '0.01,41.54805814803252'))

        def forge(s):
            series = recheck.read_series(c, recheck.MODULES[s['module_id']])
            new = recheck.digest({'series': series, 'params': s['params'],
                                  'dt': 0.01, 'steps': 50000})
            attempt = s['spine']['attempts'][0]
            for holder in (s, attempt, attempt['evidence']):
                holder['result_digest'] = new
            s['content_hash'] = new
            reseal(s)
        m, _ = self.damaged(PROD, forge)
        self.assert_result(run(m, c), 0)
        out = self.assert_result(run(m, c, '--reexecute'), 1, 'content_hash (re-executed)')
        self.assertIn('t = 0.01', out)

    def test_reexecute_tells_negative_zero_from_zero(self):
        # +0.0 == -0.0 as floats, and canonical JSON writes both as 0, so level 1
        # passes. "Bit for bit" must mean the 8 bytes of the binary64 (RECHECK-3, Q-720).
        m, c = self.damaged(PROD, edit_csv=lambda t: t.replace('\n0,30,4\n', '\n-0.0,30,4\n', 1))
        self.assert_result(run(m, c), 0)
        out = self.assert_result(run(m, c, '--reexecute'), 1, 'trajectory')
        self.assertIn('50000 of 50001 rows are identical', out)
        self.assertIn('first difference at t = -0.0', out)

    def test_same_bits(self):
        self.assertTrue(recheck.same_bits({'t': 0.0, 'n': 1.5}, {'t': 0.0, 'n': 1.5}))
        self.assertFalse(recheck.same_bits({'t': 0.0}, {'t': -0.0}))
        self.assertFalse(recheck.same_bits({'t': 0.0}, {'t': 0.0, 'n': 1.0}))
        nan = float('nan')
        self.assertTrue(recheck.same_bits({'t': nan}, {'t': nan}))

    # -- level 2: the measurement and the verdict -------------------------------

    def forged(self, *edits):
        """Level 1 accepts the copy: every digest was recomputed. Returns level 2."""
        def edit(s):
            for e in edits:
                e(s)
            reseal(s)
        m, c = self.damaged(PROD, edit)
        self.assert_result(run(m, c), 0)
        return run(m, c, '--reexecute')

    def result_line(self, got):
        return [l for l in got[1].splitlines() if l.startswith('RESULT:')][0]

    def test_measurement_and_outcome_are_recomputed(self):
        for fixture, r2 in ((PROD, '0.19934053180213784'), (HUDSON, '0.044316766611924185')):
            with self.subTest(fixture):
                out = self.assert_result(run(*paths(fixture), '--reexecute'), 0)
                self.assertIn('[MATCH] r_squared recomputed %s = recorded' % r2, out)
                self.assertIn('[MATCH] outcome recomputed FAIL = recorded', out)
                self.assertIn('[MATCH] outcome of the export recomputed FAIL = recorded', out)
                self.assertNotIn('drawn from them', out)
        out = self.assert_result(run(*paths(PROD)), 0)
        self.assertNotIn('r_squared recomputed', out)
        self.assertIn('outcome', out.split('What this script does not check')[1])

    def test_forged_r_squared(self):
        got = self.forged(lambda s: forge_r_squared(s, 0.6))
        out = self.assert_result(got, 1, 'r_squared (recomputed)')
        self.assertIn('[MISMATCH] r_squared recomputed 0.19934053180213784, recorded 0.6', out)
        self.assertNotIn('outcome', self.result_line(got))

    def test_r_squared_one_bit_off(self):
        got = self.forged(lambda s: forge_r_squared(s, 0.1993405318021379))
        self.assert_result(got, 1, 'r_squared (recomputed)')

    def test_forged_outcome(self):
        got = self.forged(lambda s: forge_outcome(s, 'PASS'))
        out = self.assert_result(got, 1, 'outcome (recomputed)')
        self.assertIn('[MISMATCH] outcome recomputed FAIL, recorded PASS', out)
        self.assertNotIn('r_squared', self.result_line(got))

    def test_forged_r_squared_and_outcome(self):
        # The outcome follows from the forged number; it must be judged by the real one.
        got = self.forged(lambda s: forge_r_squared(s, 0.6), lambda s: forge_outcome(s, 'PASS'))
        self.assert_result(got, 1, 'r_squared (recomputed)', 'outcome (recomputed)')

    def test_forged_data(self):
        def edit(s):
            data = s['run']['fit']['dataset']
            data['raw']['data']['hares'][3] = 70
            new = recheck.digest(data['raw'])
            attempt = s['spine']['attempts'][0]
            data['content_digest'] = new
            attempt['dataset']['content_digest'] = new
            attempt['evidence']['fit']['dataset_digest'] = new
        self.assert_result(self.forged(edit), 1, 'r_squared (recomputed)')

    def test_forged_outcome_of_another_attempt(self):
        def edit(s):
            other = json.loads(json.dumps(s['spine']['attempts'][0]))
            other['id'] = 'aaaaaaaa-0000-0000-0000-000000000000'
            other['criterion_outcome'] = other['evidence']['criterion_outcome'] = 'PASS'
            other['evidence_digest'] = recheck.digest(other['evidence'])
            s['spine']['attempts'].append(other)
        self.assert_result(self.forged(edit), 1, 'outcome of attempt aaaaaaaa (recomputed)')

    def ordinary_run(self, recorded_r, outcome):
        """The prod export turned into a run that is not a fit, judged by params.r."""
        def edit(s):
            attempt = s['spine']['attempts'][0]
            criterion = {'all': [{'metric': 'params.r', 'op': 'lt', 'threshold': 100}]}
            s['spine']['criterion'] = criterion
            s['spine']['criterion_digest'] = recheck.digest(criterion)
            attempt['evidence']['criterion_digest'] = s['spine']['criterion_digest']
            attempt['evidence']['fit'] = None
            s['run'].pop('fit')
            for holder in (attempt, attempt['evidence']):
                holder['measurements'] = {'params': {'r': recorded_r}}
            forge_outcome(s, outcome)
        return self.forged(edit)

    def test_ordinary_run_is_judged_by_its_result(self):
        out = self.assert_result(self.ordinary_run(169.59999521230554, 'FAIL'), 0)
        self.assertIn('[MATCH] outcome recomputed FAIL = recorded', out)
        self.assertNotIn('r_squared', out)
        self.assert_result(self.ordinary_run(1, 'PASS'), 1,
                           'params.r (recomputed)', 'outcome (recomputed)')

    def test_criterion_the_script_does_not_know(self):
        def edit(s):
            s['spine']['criterion']['all'][0]['op'] = 'near'
            s['spine']['criterion_digest'] = recheck.digest(s['spine']['criterion'])
            s['spine']['attempts'][0]['evidence']['criterion_digest'] = \
                s['spine']['criterion_digest']
        got = self.forged(edit)
        self.assert_result(got, 2)
        self.assertIn('outcome', self.result_line(got))

    def test_malformed_fit_is_not_a_verdict(self):
        # Python exits 1 on a crash; the script must not.
        def no_fit_object(s):
            for holder in (s['spine']['attempts'][0], s['spine']['attempts'][0]['evidence']):
                holder['measurements'] = {'fit': 'abc'}

        def zero_step(s):
            s['reexecution']['dt'] = 0
        for edit in (no_fit_object, zero_step):
            with self.subTest(edit.__name__):
                m, c = self.damaged(PROD, edit)
                rc, out, err = run(m, c, '--reexecute')
                self.assertNotIn('Traceback', err)
                self.assertTrue('RESULT:' in out or rc == 2, out + err)

    # -- R-squared of each column ----------------------------------------------

    def by_column(self, got):
        out = got[1].split('R-squared by column', 1)
        self.assertEqual(len(out), 2, got[1] + got[2])
        return out[1].split('\n\n', 1)[0]

    def test_columns_of_the_production_fit(self):
        for level in ([], ['--reexecute']):
            got = run(*(list(paths(PROD)) + level))
            self.assert_result(got, 0)
            block = self.by_column(got)
            self.assertIn('hares: 0.1859', block)
            self.assertIn('lynx: -0.0717', block)
            # The overall value misses the bar as well: nothing hides behind it.
            self.assertNotIn('WARNING', block)

    def test_a_run_that_is_not_a_fit_has_no_columns(self):
        self.assertNotIn('R-squared by column', run(*paths(SIR))[1])

    def test_a_pass_on_noise_is_warned_about_and_stays_a_match(self):
        # An export of a local server: SIR fitted to noise around two levels, PASS.
        got = run(*paths(SIR_NOISE))
        out = self.assert_result(got, 0)
        self.assertIn('RESULT: MATCH (exit 0)', out)
        block = self.by_column(got)
        self.assertIn('WARNING: the overall R-squared', block)
        self.assertIn('s_frac, i_frac', block)

    def test_columns_never_change_the_result(self):
        def beyond_the_csv(s):
            s['run']['fit']['dataset']['raw']['data']['year'][20] = 501.0

        def no_data(s):
            s['run']['fit']['dataset']['raw'] = None

        def other_r_squared(s):
            s['run']['fit']['r_squared'] = 0.9

        def broken(s):
            s['run']['fit']['dataset']['binding'] = 'abc'
        for edit, why in ((beyond_the_csv, 'the data reach t = 501, the CSV ends at t = 500'),
                          (no_data, 'the export carries no data set'),
                          (other_r_squared, 'do not give the R-squared of the export'),
                          (broken, 'does not hold a usable fit')):
            with self.subTest(edit.__name__):
                m, c = self.damaged(PROD, edit)
                got = run(m, c)
                self.assertIn('not checked: ', self.by_column(got))
                self.assertIn(why, self.by_column(got))
                self.assertNotIn('R-squared by column', self.result_line(got))

    def test_a_constant_column_is_not_defined(self):
        self.assertIsNone(recheck.r_squared([0.1] * 7, [0.1] * 7))
        self.assertEqual(recheck.r_squared([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]), 1.0)

    def test_data_far_beyond_the_horizon_do_not_run_away(self):
        def edit(s):
            data = s['run']['fit']['dataset']
            data['raw']['data']['year'][20] = 1e15
            new = data['content_digest'] = recheck.digest(data['raw'])
            s['spine']['attempts'][0]['evidence']['fit']['dataset_digest'] = new
        got = self.forged(edit)
        self.assert_result(got, 2)
        self.assertIn('r_squared', self.result_line(got))

    def test_r_squared_vectors(self):
        # Times between grid points, before 0 and beyond the export's horizon; constant
        # data. The Rust test gets the same numbers from the fitting code itself.
        gene = recheck.MODULES['rosenzweig_macarthur']
        with open(os.path.join(FIXTURES, 'r_squared_vectors.json'), encoding='utf-8') as f:
            cases = json.load(f)
        for case in cases:
            with self.subTest(case['what']):
                params, _ = recheck.resolve_params(case['params'], gene)
                series = recheck.rm_simulate(params, gene['dt'], gene['steps'])
                got = recheck.fit_r_squared(series, params, gene['dt'], case['data'],
                                            case['binding'])
                self.assertEqual(got, case['r_squared'])

    def test_outcome_vectors(self):
        # The same file is checked against the kernel by the Rust test.
        with open(os.path.join(FIXTURES, 'outcome_vectors.json'), encoding='utf-8') as f:
            cases = json.load(f)
        self.assertEqual({c['outcome'] for c in cases},
                         {'PASS', 'PARTIAL', 'FAIL', 'INCONCLUSIVE', 'NOT_APPLICABLE'})
        for case in cases:
            with self.subTest(case['what']):
                self.assertEqual(recheck.expected_outcome(
                    case['criterion'], case['measurements'], case['is_fit']), case['outcome'])

    def test_negative_densities_are_set_to_zero(self):
        # The exports above never need this rule. The Rust test checks the same hashes.
        gene = recheck.MODULES['rosenzweig_macarthur']
        with open(os.path.join(FIXTURES, 'rm_clamp.json'), encoding='utf-8') as f:
            cases = json.load(f)
        for case in cases:
            with self.subTest(case['what']):
                params, _ = recheck.resolve_params(case['params'], gene)
                series = recheck.rm_simulate(params, gene['dt'], gene['steps'])
                result = recheck.build_result(series, params, gene['dt'], gene['steps'])
                self.assertEqual(recheck.digest(result), case['content_hash'])

    def test_reexecute_other_module(self):
        rc, out, err = run(*paths(SIR), '--reexecute')
        self.assertEqual(rc, 2, out + err)
        self.assertIn('re-execution not supported for sir', out + err)

    def test_reexecute_does_not_run_away(self):
        m, c = self.damaged(PROD, lambda s: s['reexecution'].update(steps=10 ** 15))
        self.assert_result(run(m, c, '--reexecute'), 1, 'content_hash')

    # -- what cannot be judged -------------------------------------------------

    def test_unusable_input(self):
        manifest, csv = paths(PROD)
        bad = os.path.join(self.tmp, 'bad.json')
        for text in ('', '[]', '{"a": 1, "a": 2}', '{"system": 3}', '{"x": NaN}',
                     '[' * 100000, '{"manifest_version": "1", "system": {}}'):
            with self.subTest(text[:40]):
                with open(bad, 'w') as f:
                    f.write(text)
                self.assertEqual(run(bad, csv)[0], 2)
        self.assertEqual(run(manifest)[0], 2)
        self.assertEqual(run(manifest, bad)[0], 2)
        self.assertEqual(run(manifest, os.path.join(self.tmp, 'absent.csv'))[0], 2)
        self.assertEqual(run(manifest, paths(SIR)[1])[0], 2)  # the CSV of another module

    def test_unchecked_digest_is_not_a_pass(self):
        # An export sealed before D-143 carries no data set: nothing failed, yet
        # dataset_digest was not checked.
        m, c = self.damaged(PROD, lambda s: s['run']['fit']['dataset'].pop('raw'))
        out = self.assert_result(run(m, c), 2)
        self.assertIn('dataset_digest', out.split('RESULT:')[1])

    def test_unknown_module(self):
        def edit(s):
            s['module_id'] = s['spine']['attempts'][0]['evidence']['module_id'] = 'my\x1b[31mgene'
            reseal(s)
        m, c = self.damaged(PROD, edit)
        out = self.assert_result(run(m, c), 2)
        self.assertIn('content_hash', out.split('RESULT:')[1])
        self.assertNotIn('\x1b', out)

    def test_module_table(self):
        # fixtures/modules.json is checked against the genes by the Rust test.
        with open(os.path.join(FIXTURES, 'modules.json'), encoding='utf-8') as f:
            table = json.load(f)
        mine = {m: {'series': [list(pair) for pair in g['series']], 'defaults': g['defaults'],
                    'dt': g['dt'], 'steps': g['steps']} for m, g in recheck.MODULES.items()}
        self.assertEqual(mine, table)

    # -- canonical form --------------------------------------------------------

    def test_jcs_vectors(self):
        # The same file is checked against the kernel by the Rust test.
        with open(os.path.join(FIXTURES, 'jcs_vectors.json'), encoding='utf-8') as f:
            vectors = json.load(f)
        self.assertGreater(len(vectors), 20)
        for v in vectors:
            self.assertEqual(recheck.jcs(v['value']), v['jcs'])

    def test_dataset_whose_column_name_continues_another(self):
        # D-144. The Rust test builds the same digest from the CSV with the kernel.
        with open(os.path.join(FIXTURES, 'dataset_key_order.json'), encoding='utf-8') as f:
            d = json.load(f)
        data = recheck.jcs(d['raw']['data'])
        self.assertLess(data.index('"hares":'), data.index('"hares (thousands)":'))
        self.assertEqual(recheck.digest(d['raw']), d['content_digest'])


if __name__ == '__main__':
    unittest.main()
