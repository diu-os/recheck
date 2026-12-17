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


if __name__ == '__main__':
    unittest.main()
