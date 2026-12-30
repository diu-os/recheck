#!/usr/bin/env python3
"""Re-check a DIU OS export offline. Python 3.8 or newer, standard library only.

usage: python3 -I recheck.py MANIFEST.json TIMESERIES.csv [--reexecute]

Level 1 (always): recompute every digest of the export from the files alone.
Level 2 (--reexecute, module rosenzweig_macarthur only): solve the model again
from the parameters in the export and compare the trajectory with the CSV; work
out R-squared from that trajectory and the data, and the outcome (PASS, FAIL,
...) from the criterion.

For a fit both levels also print R-squared of each data column. That is
information for the reader: it does not change the result or the exit code.

Exit codes
  0  every digest was recomputed and matches
  1  at least one value does not match; the RESULT line names it
  2  nothing failed, but something could not be checked, or the input is unusable

This script shares no code with DIU OS. "Repeats" names the function of the
DIU OS source tree whose rule a function here follows; README.md states the
same rules in words.
"""
import argparse
import csv
import decimal
import hashlib
import json
import math
import re
import struct
import sys
import time

GATEWAY = 'apps/api-gateway/src/routes/'

# Per module: CSV header -> key in the hashed series; the input keys that enter
# the hash, with the gene's defaults; the integration grid for exports sealed
# before the manifest carried it. `fitted`: the series a fit compares with data.
# Repeats: build_result, MANIFEST and the *_DT / *_STEPS constants of each gene.
MODULES = {
    'rosenzweig_macarthur': {
        'series': (('t', 't'), ('N', 'n'), ('P', 'p')),
        'fitted': ('n', 'p'),
        'defaults': {'r': 1.0, 'K': 3.0, 'a': 1.0, 'h': 0.5, 'e': 0.5, 'd': 0.25,
                     'N0': 1.0, 'P0': 1.0},
        'dt': 0.01, 'steps': 50000,
        'grid_source': 'RM_DT, RM_STEPS in ' + GATEWAY + 'rm.rs',
        'source': GATEWAY + 'rm.rs',
    },
    'sir': {
        'series': (('t', 't'), ('S', 's'), ('I', 'i'), ('R', 'r')),
        'fitted': ('s', 'i'),
        'defaults': {'beta': 0.3, 'gamma': 0.1, 'S0': 0.99, 'I0': 0.01},
        'dt': 0.01, 'steps': 16000,
        'grid_source': 'SIR_DT, SIR_STEPS in ' + GATEWAY + 'sir.rs',
        'source': GATEWAY + 'sir.rs',
    },
    'seir_latent': {
        'series': (('t', 't'), ('S', 's'), ('E', 'e'), ('I', 'i'), ('R', 'r')),
        'defaults': {'beta': 0.3, 'gamma': 0.1, 'sigma': 0.2, 'S0': 0.99, 'E0': 0.0,
                     'I0': 0.01},
        'dt': 0.01, 'steps': 20000,
        'grid_source': 'SEIR_DT, SEIR_STEPS in ' + GATEWAY + 'seir.rs',
        'source': GATEWAY + 'seir.rs',
    },
    'burton_dst': {
        'series': (('t', 't'), ('Dst', 'dst')),
        'defaults': {'V_kms': 500.0, 'Bz_nT': -10.0, 'tau_h': 8.0, 'Q_scale': 0.005,
                     'pulse_h': 6.0},
        'dt': 0.05, 'steps': 960,
        'grid_source': 'DST_DT, DST_STEPS in ' + GATEWAY + 'dst.rs',
        'source': GATEWAY + 'dst.rs',
    },
}
REEXECUTABLE = 'rosenzweig_macarthur'
RUN_SCHEMA = 'diu.evidence/1'
EXPORT_SCHEMA = 'diu.export-evidence/1'


class Unusable(Exception):
    """The input cannot be judged: exit 2."""


class NotHashable(Exception):
    """The value has no canonical form (a non-finite number, a lone surrogate)."""


# -- Canonical JSON and the digest --------------------------------------------

def es6_number(x):
    """A number as ECMAScript prints it: 30.0 -> 30, 1e-7 -> 1e-7, 1e21 -> 1e+21.

    Repeats: serde_jcs 0.1.0, write_f64 / write_i64 / write_u64. A JSON integer
    that fits 64 bits is printed digit for digit, beyond 2^53 too.
    """
    if isinstance(x, int):
        if -2 ** 63 <= x < 2 ** 64:
            return str(x)
        try:
            x = float(x)
        except OverflowError:
            raise NotHashable('number out of range')
    if not math.isfinite(x):
        raise NotHashable('non-finite number')
    if x == 0:
        return '0'
    text = repr(x)  # shortest digits that read back as the same double
    if 'e' not in text:
        return text[:-2] if text.endswith('.0') else text
    if x < 0:
        return '-' + es6_number(-x)
    t = decimal.Decimal(text).normalize().as_tuple()
    digits = ''.join(map(str, t.digits))
    k = len(digits)
    n = t.exponent + k  # value = 0.d1..dk * 10^n
    if k <= n <= 21:
        return digits + '0' * (n - k)
    if 0 < n <= 21:
        return digits[:n] + '.' + digits[n:]
    if -6 < n <= 0:
        return '0.' + '0' * (-n) + digits
    mantissa = digits[0] + ('.' + digits[1:] if k > 1 else '')
    return '%se%s%d' % (mantissa, '+' if n > 0 else '-', abs(n - 1))


ESCAPES = {'"': '\\"', '\\': '\\\\', '\b': '\\b', '\f': '\\f', '\n': '\\n',
           '\r': '\\r', '\t': '\\t'}


def jcs_string(s):
    return '"' + ''.join(
        ESCAPES.get(ch) or ('\\u%04x' % ord(ch) if ord(ch) < 0x20 else ch) for ch in s) + '"'


def jcs(v):
    """Canonical JSON text. Repeats: kernel/src/digest.rs::canonical_json."""
    if v is None:
        return 'null'
    if v is True:
        return 'true'
    if v is False:
        return 'false'
    if isinstance(v, (int, float)):
        return es6_number(v)
    if isinstance(v, str):
        return jcs_string(v)
    if isinstance(v, list):
        return '[' + ','.join(map(jcs, v)) + ']'
    # RFC 8785: members are sorted by the UTF-16 units of the bare name.
    names = sorted(v, key=lambda k: k.encode('utf-16-be', 'surrogatepass'))
    return '{' + ','.join(jcs_string(k) + ':' + jcs(v[k]) for k in names) + '}'


def digest(v):
    """Repeats: kernel/src/digest.rs::canonical_digest (canonical JSON, SHA-256, hex)."""
    try:
        return hashlib.sha256(jcs(v).encode('utf-8')).hexdigest()
    except UnicodeEncodeError:
        raise NotHashable('a string is not valid Unicode')


# -- The hashed objects -------------------------------------------------------

def build_result(series, params, dt, steps):
    """Repeats: build_result in rm.rs, sir.rs, seir.rs, dst.rs. -> content_hash"""
    return {'series': series, 'params': params, 'dt': dt, 'steps': steps}


def export_evidence(run_id, attempts):
    """Repeats: evidence.rs::export_evidence and export_attempt. -> export evidence_digest"""
    return {'schema': EXPORT_SCHEMA, 'run_id': run_id,
            'attempts': [{'run_id': a['id'], 'result_digest': a['result_digest'],
                          'evidence_digest': a['evidence_digest']} for a in attempts]}


def resolve_params(recorded, gene):
    """The parameters as hashed: each input key of the gene, its default if not sent.

    Repeats: params_from_manifest in rm.rs, sir.rs, seir.rs, dst.rs.
    """
    params, defaulted = {}, []
    for key, default in gene['defaults'].items():
        value = recorded.get(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            params[key] = float(value)
        else:
            params[key] = default
            defaulted.append(key)
    return params, defaulted


# -- Level 2: the Rosenzweig-MacArthur model ----------------------------------

def rm_derivatives(p, n, pred):
    """Repeats: rm.rs::holling_type_ii, logistic_growth, rm_derivatives.

    The order of operations matters: another order may change the last bit.
    """
    functional = p['a'] * n / (1.0 + p['a'] * p['h'] * n)
    dn = p['r'] * n * (1.0 - n / p['K']) - functional * pred
    dpred = p['e'] * functional * pred - p['d'] * pred
    return dn, dpred


def rm_simulate(p, dt, steps):
    """Classic fixed-step RK4, negative densities set to zero after each step.

    Repeats: rm.rs::simulate.
    """
    n, pred = p['N0'], p['P0']
    out = [{'t': 0.0, 'n': n, 'p': pred}]
    for i in range(1, steps + 1):
        k1n, k1p = rm_derivatives(p, n, pred)
        k2n, k2p = rm_derivatives(p, n + 0.5 * dt * k1n, pred + 0.5 * dt * k1p)
        k3n, k3p = rm_derivatives(p, n + 0.5 * dt * k2n, pred + 0.5 * dt * k2p)
        k4n, k4p = rm_derivatives(p, n + dt * k3n, pred + dt * k3p)
        n += dt / 6.0 * (k1n + 2.0 * k2n + 2.0 * k3n + k4n)
        pred += dt / 6.0 * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        if n < 0.0:
            n = 0.0
        if pred < 0.0:
            pred = 0.0
        out.append({'t': i * dt, 'n': n, 'p': pred})
    return out


# -- Level 2: the measurement -------------------------------------------------

# A data set may reach beyond the horizon of the export; the model is then solved
# further, up to this many steps (years 1900-2000 at dt = 0.01 need 200000).
MAX_FIT_STEPS = 1000000


def number(v):
    """A JSON number as a double, anything else as None (true is not a number)."""
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def column(data, name):
    values = data.get(name)
    if not isinstance(values, list) or None in map(number, values):
        raise Unusable('the data set has no numeric column %s' % safe(name))
    return [number(v) for v in values]


def interpolate(series, key, dt, t):
    """The model between two grid points, on a straight line; outside the grid, its end.

    Repeats: fit.rs::interpolate_grid.
    """
    last = len(series) - 1
    if t <= 0.0:
        return series[0][key]
    if t >= last * dt:
        return series[last][key]
    x = t / dt
    i = math.floor(x)
    return series[i][key] + (series[i + 1][key] - series[i][key]) * (x - i)


def fit_r_squared(series, params, dt, data, binding):
    """One R-squared over all observed values, prey and predators together.

    Repeats: fit.rs::bind_data, run_solver (the horizon) and the R-squared part of
    fitting/mod.rs::fit. Plain loops on purpose: since Python 3.12 sum() corrects
    rounding errors, which the original does not do.
    """
    if not isinstance(data, dict) or not isinstance(binding, dict):
        raise Unusable('the export does not say which data columns were fitted')
    times = column(data, binding['independent'])
    keys = ('n', 'p')
    observed = [column(data, binding['observables'][key]) for key in keys]
    if any(len(values) != len(times) for values in observed):
        raise Unusable('the data columns differ in length')
    if not dt > 0 or not all(map(math.isfinite, times)):
        raise Unusable('the time step or the data times are not usable')

    need = max(math.ceil(max([0.0] + times) / dt), 1)
    if need > MAX_FIT_STEPS:
        raise Unusable('the data times need %d steps, the limit is %d' % (need, MAX_FIT_STEPS))
    if need >= len(series):
        series = rm_simulate(params, dt, need)
    series = series[:need + 1]

    total, count = 0.0, 0
    for row in range(len(times)):
        for values in observed:
            total += values[row]
            count += 1
    mean = total / count if count else 0.0
    ss_tot = ss_res = 0.0
    for row, t in enumerate(times):
        for key, values in zip(keys, observed):
            off_mean = values[row] - mean
            ss_tot += off_mean * off_mean
            residual = interpolate(series, key, dt, t) - values[row]
            ss_res += residual * residual
    return 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 0.0


# -- R-squared of each column -------------------------------------------------

def r_squared(observed, model):
    """R-squared against the mean of `observed`; None if all its values are equal.

    Repeats: fitting/metrics.rs::r_squared.
    """
    if all(v == observed[0] for v in observed):
        return None
    total = 0.0
    for v in observed:
        total += v
    mean = total / len(observed)
    ss_tot = ss_res = 0.0
    for v, m in zip(observed, model):
        ss_tot += (v - mean) * (v - mean)
        ss_res += (m - v) * (m - v)
    return 1.0 - ss_res / ss_tot if ss_tot > 0.0 else None


def columns_r_squared(gene, series, dt, fit):
    """[(column name, R-squared or None)] of a fit, from the CSV as it stands.

    The model is not solved here, so the data must lie within the CSV.
    """
    if 'fitted' not in gene:
        raise Unusable('this script does not know which series of the module were fitted')
    dataset = fit['dataset']
    if dataset.get('raw') is None:
        raise Unusable('the export carries no data set')
    data, binding = dataset['raw']['data'], dataset['binding']
    times = column(data, binding['independent'])
    names = [binding['observables'][key] for key in gene['fitted']]
    observed = [column(data, name) for name in names]
    if not times or any(len(values) != len(times) for values in observed):
        raise Unusable('the data columns are empty or differ in length')
    if not dt > 0 or not all(map(math.isfinite, times)):
        raise Unusable('the time step or the data times are not usable')
    need = max(math.ceil(max([0.0] + times) / dt), 1)
    if need >= len(series):
        raise Unusable('the data reach t = %s, the CSV ends at t = %s'
                       % (es6_number(max(times)), es6_number(series[-1]['t'])))
    solved = series[:need + 1]
    model = [[interpolate(solved, key, dt, t) for t in times] for key in gene['fitted']]

    # The same predictions must give the overall value the export states. If they
    # do not, their columns say nothing about the recorded fit.
    rows = range(len(times))
    overall = r_squared([values[i] for i in rows for values in observed],
                        [values[i] for i in rows for values in model])
    stated = number(fit.get('r_squared'))
    if stated is None or abs((overall or 0.0) - stated) > 1e-9 * max(1.0, abs(stated)):
        raise Unusable('the CSV and the data do not give the R-squared of the export')
    return [(name, r_squared(o, m)) for name, o, m in zip(names, observed, model)]


# -- Level 2: the verdict -----------------------------------------------------

COMPARE = {'lt': lambda x, bar: x < bar, 'le': lambda x, bar: x <= bar,
           'gt': lambda x, bar: x > bar, 'ge': lambda x, bar: x >= bar}


def lookup(root, path):
    """The value at a dotted path through objects; None if absent or null."""
    for key in path.split('.'):
        root = root.get(key) if isinstance(root, dict) else None
    return root


def conditions(criterion):
    """The conditions of a criterion; a kind this script does not know is refused."""
    found = [] if criterion is None else criterion.get('all', [])
    for c in found:
        if (c['op'] != 'within' and c['op'] not in COMPARE) or number(c['threshold']) is None:
            raise Unusable('the criterion has a condition this script does not know')
    return found


def condition_holds(c, measurements):
    """True, False, 'absent', or 'unmeasurable' (there, but not a usable number).

    Repeats: kernel/src/criterion.rs::Criterion::verdict.
    """
    raw = lookup(measurements, c['metric'])
    if raw is None:
        return 'absent'
    value, bar = number(raw), number(c['threshold'])
    if value is None or not math.isfinite(value):
        return 'unmeasurable'
    if c['op'] == 'within':
        tolerance = number(c.get('tolerance'))
        if tolerance is None or not 0.0 <= tolerance < math.inf:
            return 'unmeasurable'
        return abs(value - bar) <= tolerance
    return COMPARE[c['op']](value, bar)


def fit_is_measured(measurements):
    """Repeats: kernel/src/criterion.rs::fit_no_measurement (here True = measured)."""
    def get(key):
        return number(lookup(measurements, 'fit.' + key))
    r_squared = get('r_squared')
    return (get('converged') == 1.0
            and not (get('stalled') == 1.0 and get('gradient_norm') == 0.0)
            and r_squared is not None and math.isfinite(r_squared)
            and get('within_bounds') == 1.0)


def expected_outcome(criterion, measurements, is_fit):
    """Repeats: kernel/src/criterion.rs::evaluate_fit (a fit) and evaluate (other runs)."""
    if is_fit and not fit_is_measured(measurements):
        return 'INCONCLUSIVE'
    found = [condition_holds(c, measurements) for c in conditions(criterion)]
    if all(v == 'absent' for v in found):  # also when there are no conditions
        return 'NOT_APPLICABLE'
    if False in found:
        return 'PARTIAL' if True in found else 'FAIL'
    return 'PASS' if all(v is True for v in found) else 'INCONCLUSIVE'


# -- Reading ------------------------------------------------------------------

def unique_keys(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise Unusable('the manifest repeats a key inside one object')
    return obj


def reject_constant(name):
    raise Unusable('the manifest contains %s, which is not JSON' % name)


def read_manifest(path):
    try:
        with open(path, encoding='utf-8-sig') as f:
            doc = json.load(f, object_pairs_hook=unique_keys, parse_constant=reject_constant)
    except (OSError, ValueError, RecursionError) as e:
        raise Unusable('cannot read the manifest: %s' % e)
    if isinstance(doc, dict):
        doc = doc.get('sealed_manifest', doc)  # the page wraps the manifest, the API does not
    if not isinstance(doc, dict) or not isinstance(doc.get('system'), dict):
        raise Unusable('this is not a DIU OS export manifest')
    if doc.get('manifest_version') not in ('2', '3'):
        raise Unusable('manifest version %s is not supported, only "2" and "3"'
                       % json.dumps(doc.get('manifest_version')))
    return doc['system']


NUMBER = re.compile(r'-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?\Z')


def read_series(path, gene):
    """Repeats (backwards): exports.rs::download_timeseries_csv."""
    names = [name for name, _ in gene['series']]
    keys = [key for _, key in gene['series']]
    series = []
    try:
        with open(path, newline='', encoding='utf-8-sig') as f:
            rows = csv.reader(f)
            header = next(rows, [])
            if header != names:
                raise Unusable('the CSV header is %s, expected %s'
                               % (','.join(header)[:80], ','.join(names)))
            for row in rows:
                if len(row) != len(keys) or not all(map(NUMBER.match, row)):
                    raise Unusable('CSV line %d is not %d numbers' % (rows.line_num, len(keys)))
                series.append(dict(zip(keys, map(float, row))))
    except (OSError, ValueError, csv.Error) as e:
        raise Unusable('cannot read the CSV: %s' % e)
    return series


# -- Report -------------------------------------------------------------------

def safe(v):
    """Text from the files may hold control characters; print none of them."""
    return ascii(v if isinstance(v, str) else json.dumps(v))[1:-1]


class Report:
    def __init__(self):
        self.counts = {}
        self.failed = []
        self.unchecked = []

    def _count(self, section, ok):
        good, total = self.counts.get(section, (0, 0))
        self.counts[section] = (good + ok, total + 1)

    def digest(self, section, name, make, recorded):
        """Recompute a digest and print both values in full."""
        try:
            computed = digest(make())
        except NotHashable as e:
            computed = 'none (%s)' % e
        ok = computed == recorded
        self._count(section, ok)
        if not ok:
            self.failed.append(name)
        print('  [%s] %s' % ('MATCH' if ok else 'MISMATCH', name))
        print('      computed %s' % computed)
        print('      recorded %s' % safe(recorded))

    def same(self, name, left, right):
        """Two places of the manifest that must say the same thing."""
        try:
            ok = jcs(left) == jcs(right)
        except NotHashable:
            ok = False
        self._count('repeat', ok)
        if ok:
            print('  [MATCH] %s' % name)
        else:
            self.failed.append(name)
            print('  [MISMATCH] %s: %s / %s' % (name, safe(left)[:200], safe(right)[:200]))

    def recomputed(self, name, computed, recorded):
        """A value worked out again from the files, next to the one the export states."""
        try:
            ok = jcs(computed) == jcs(recorded)
        except NotHashable:
            ok = False
        self._count('reexecute', ok)
        if ok:
            print('  [MATCH] %s recomputed %s = recorded' % (name, safe(computed)[:200]))
        else:
            self.failed.append(name + ' (recomputed)')
            print('  [MISMATCH] %s recomputed %s, recorded %s'
                  % (name, safe(computed)[:200], safe(recorded)[:200]))

    def skip(self, name, why):
        self.unchecked.append(name)
        print('  [NOT CHECKED] %s: %s' % (name, why))

    def line(self, title, section):
        good, total = self.counts.get(section, (0, 0))
        print('  %-20s: %d of %d match' % (title, good, total))


def check_level_1(rep, s, series, params, dt, steps):
    spine, run = s['spine'], s['run']
    attempts = spine['attempts']

    print('\nLevel 1: digests recomputed from the files')
    if series is None:
        rep.skip('content_hash', 'module %s is unknown to this script' % safe(s['module_id']))
    else:
        rep.digest('digest', 'content_hash',
                   lambda: build_result(series, params, dt, steps), s['content_hash'])

    criterion = spine['criterion']
    if criterion is None and spine['criterion_digest'] is None:
        print('  [NONE] criterion_digest: the experiment declared no criterion')
    else:
        # Repeats: kernel/src/criterion.rs::CriterionSet::digest.
        rep.digest('digest', 'criterion_digest', lambda: criterion, spine['criterion_digest'])

    for a in attempts:
        name = 'run evidence_digest %s' % safe(a['id'])
        if a['evidence'] is None and a['evidence_digest'] is None:
            rep.skip(name, 'recorded before DIU OS stored evidence')
            continue
        if isinstance(a['evidence'], dict) and a['evidence'].get('schema') != RUN_SCHEMA:
            rep.skip(name, 'unknown schema %s' % safe(a['evidence'].get('schema')))
            continue
        # Repeats: evidence.rs::run_evidence.
        rep.digest('digest', name, lambda: a['evidence'], a['evidence_digest'])

    if s['evidence'].get('schema') != EXPORT_SCHEMA:
        rep.skip('export evidence_digest', 'unknown schema %s' % safe(s['evidence'].get('schema')))
    else:
        rep.digest('digest', 'export evidence_digest',
                   lambda: export_evidence(run['id'], attempts), s['evidence']['evidence_digest'])

    fit = run.get('fit')
    if fit:
        data = fit['dataset']
        if data.get('raw') is None:
            rep.skip('dataset_digest', 'the export carries no data set (sealed before DIU OS '
                                       'put it there)')
        else:
            # Repeats: datasets.rs::canonical_form.
            rep.digest('digest', 'dataset_digest', lambda: data['raw'], data['content_digest'])

    print('\nRepeat comparisons: the same value in two places of the manifest')
    rep.same('system.result_digest = content_hash', s['result_digest'], s['content_hash'])
    for a in attempts:
        ev = a['evidence']
        if not isinstance(ev, dict):
            continue
        tag = 'attempt %s: ' % safe(a['id'])[:8]
        for key in ('result_digest', 'criterion_outcome', 'measurements'):
            rep.same(tag + key + ' = evidence', a[key], ev[key])
        rep.same(tag + 'criterion_digest = evidence', spine['criterion_digest'],
                 ev['criterion_digest'])
    mine = [a for a in attempts if a['id'] == run['id']]
    rep.same('the exported run is listed once among the attempts', len(mine), 1)
    if len(mine) == 1:
        a, ev = mine[0], mine[0]['evidence']
        rep.same('exported run: result_digest = content_hash', a['result_digest'],
                 s['content_hash'])
        rep.same('exported run: evidence_digest = attempt', run['evidence_digest'],
                 a['evidence_digest'])
        rep.same('spine.criterion_outcome = attempt', spine['criterion_outcome'],
                 a['criterion_outcome'])
        if isinstance(ev, dict):
            for key in ('params', 'module_id', 'engine_ref'):
                rep.same('system.%s = evidence' % key, s[key], ev[key])
            rep.same('run.fit present = evidence.fit present', bool(fit), ev['fit'] is not None)
            if fit and ev['fit'] is not None:
                data = fit['dataset']
                rep.same('run.fit.dataset digest = evidence', data['content_digest'],
                         ev['fit']['dataset_digest'])
                rep.same('run.fit.dataset binding = evidence', data['binding'],
                         ev['fit']['binding'])
                # A fit recorded without measurements has no r_squared on either side.
                measured = (ev['measurements'].get('fit') or {}).get('r_squared')
                rep.same('run.fit.r_squared = evidence', fit['r_squared'], measured)


def print_bar_source(s):
    """Where the bar was published, for a check by hand: the script has no network.

    Neither a match nor a mismatch, so it does not change the result.
    """
    spine = s['spine']
    if not spine['criterion']:
        return
    print('\nThe bar: was it set before the run?')
    if 'criterion_source' in spine:
        source, declared_by = spine['criterion_source'], spine['declared_by']
        gap = 'run predates PREREG-1b'
    else:
        # Manifest version 2. The list of experiments may still say who declared it.
        source, gap = None, 'export predates PREREG-1b'
        declared_by = next((e.get('declared_by') for e in spine.get('hypothesis_experiments') or []
                            if e.get('id') == spine['experiment_id']), None)
    if source is not None:
        where = [source[k] for k in ('crate', 'version', 'constant')]
        if not all(isinstance(v, str) for v in where):
            raise Unusable('system.spine.criterion_source is malformed')
        crate, version, constant = map(safe, where)
        bars = ', '.join(es6_number(c['threshold']) for c in conditions(spine['criterion']))
        print('  criterion bar %s = %s %s %s; check the publication date on crates.io'
              % (bars, crate, version, constant))
        print('  Two things to compare yourself; this script has no network:')
        print('    1. https://crates.io/crates/%s/%s was published before the run,' % (crate, version))
        print('       %s (the clock of the DIU OS server)' % safe(s['run']['created_at']))
        print('    2. %s in https://docs.rs/%s/%s is %s' % (constant, crate, version, bars))
    elif declared_by == 'author':
        print('  criterion bar: not checked: declared by the author; only the DIU OS server says when')
    else:
        print('  criterion bar: not checked: %s' % gap)
        if declared_by == 'server':
            print('  set in the server code before this run (not provable from the export)')


def print_columns(s, gene, series, dt):
    """R-squared of each data column. Neither a match nor a mismatch."""
    fit = s['run'].get('fit')
    if not fit:
        return
    print('\nR-squared by column (information, not part of the result)')
    try:
        if gene is None or not series:
            raise Unusable('module %s is unknown to this script' % safe(s['module_id']))
        found = columns_r_squared(gene, series, dt, fit)
        bars = [c for c in conditions(s['spine']['criterion'])
                if c['metric'] == 'fit.r_squared' and c['op'] in ('ge', 'gt')]
    except Unusable as e:
        print('  not checked: %s' % e)
        return
    except (KeyError, TypeError, AttributeError, ValueError, ArithmeticError):
        print('  not checked: the export does not hold a usable fit')
        return
    for name, value in found:
        print('  %s: %s' % (safe(name), 'not defined, the column is constant' if value is None
                            else '%.4f' % value))
    stated = number(fit['r_squared'])
    for c in bars:
        clears = lambda v: COMPARE[c['op']](v, number(c['threshold']))  # noqa: E731
        low = [safe(name) for name, v in found if v is None or not clears(v)]
        if clears(stated) and low:
            print('  WARNING: the overall R-squared, %.4f, clears the bar %s %s, but not every'
                  % (stated, '>' if c['op'] == 'gt' else '>=', es6_number(c['threshold'])))
            print('  column does: %s. The overall value mixes columns with different' % ', '.join(low))
            print('  levels and can be high even when no column is described.')


def same_bits(a, b):
    """Two rows hold the same keys and the same 8 bytes of binary64 under each.

    Not `==`: as floats +0.0 == -0.0, and the canonical JSON writes both as 0.
    """
    return a.keys() == b.keys() and all(
        struct.pack('<d', a[k]) == struct.pack('<d', b[k]) for k in a)


def check_level_2(rep, s, series, params, dt, steps):
    print('\nLevel 2: the model solved again from params, dt and steps')
    name = 'content_hash (re-executed)'
    if steps + 1 != len(series):
        # Also keeps a damaged step count from running for hours.
        rep.failed.append(name)
        rep._count('reexecute', False)
        print('  [MISMATCH] %s: %d steps need %d rows, the CSV has %d; not solved'
              % (name, steps, steps + 1, len(series)))
        return
    started = time.perf_counter()
    try:
        again = rm_simulate(params, dt, steps)
    except ZeroDivisionError:
        rep.failed.append(name)
        rep._count('reexecute', False)
        print('  [MISMATCH] %s: these parameters divide by zero' % name)
        return
    took = time.perf_counter() - started
    differ = [i for i in range(len(series)) if not same_bits(again[i], series[i])]
    rep._count('reexecute', not differ)
    print('  [%s] trajectory: %d of %d rows are identical to the CSV, bit for bit'
          % ('MISMATCH' if differ else 'MATCH', len(series) - len(differ), len(series)))
    if differ:
        rep.failed.append('trajectory')
        i = differ[0]
        print('      first difference at t = %r' % series[i]['t'])
        print('      re-executed %r' % again[i])
        print('      CSV         %r' % series[i])
    rep.digest('reexecute', name, lambda: build_result(again, params, dt, steps),
               s['content_hash'])
    print('  Re-execution took %.2f s' % took)
    check_verdict(rep, s, again, params, dt, steps)


def recompute_measurements(rep, s, ev, again, params, dt, steps):
    """What the exported run measured, from the new trajectory. Prints the comparison."""
    recorded = ev['measurements']
    if ev['fit'] is None:
        # Not a fit: the criterion reads the result itself. Repeats: evidence.rs::measurements_for.
        result = build_result(again, params, dt, steps)
        for c in conditions(s['spine']['criterion']):
            rep.recomputed('measurement %s' % safe(c['metric']), lookup(result, c['metric']),
                           lookup(recorded, c['metric']))
        return result
    data = (s['run'].get('fit') or {}).get('dataset') or {}
    if data.get('raw') is None:
        raise Unusable('the export carries no data set')
    r_squared = fit_r_squared(again, params, dt, data['raw']['data'], data['binding'])
    # Exact: the original stores the double unrounded (fit.rs::fit_measurements).
    rep.recomputed('r_squared', r_squared, lookup(recorded, 'fit.r_squared'))
    # The rest is the solver's report on itself; the fit is not repeated here.
    return {'fit': dict(lookup(recorded, 'fit') or {}, r_squared=r_squared)}


def check_verdict(rep, s, again, params, dt, steps):
    spine = s['spine']
    for a in spine['attempts']:
        ev = a['evidence']
        if not isinstance(ev, dict) or ev.get('schema') != RUN_SCHEMA:
            continue  # level 1 has named it as not checked
        mine = a['id'] == s['run']['id']
        name = 'outcome' if mine else 'outcome of attempt %s' % safe(a['id'])[:8]
        what = 'r_squared and outcome' if mine and ev['fit'] is not None else name
        try:
            measured = ev['measurements']
            if mine:
                measured = recompute_measurements(rep, s, ev, again, params, dt, steps)
            what = name
            outcome = expected_outcome(spine['criterion'], measured, ev['fit'] is not None)
        except Unusable as e:
            rep.skip(what, str(e))
            continue
        rep.recomputed(name, outcome, a['criterion_outcome'])
        if mine:
            rep.recomputed('outcome of the export', outcome, spine['criterion_outcome'])


def print_limits(module_id, reexecuted, has_fit, attempts):
    print('\nWhat this script does not check')
    if not reexecuted:
        hint = ('run again with --reexecute' if module_id == REEXECUTABLE
                else '--reexecute does not support this module')
        print('  - that the model gives this CSV for these parameters (%s)' % hint)
        print('  - that the measurements, and the outcome (PASS, FAIL, ...) drawn from them,')
        print('    are right (same)')
    if has_fit:
        print('  - that the data are right: their values, units and source')
        print('  - that repeating the fit gives these parameters. What the solver reported about')
        print('    itself (converged, stalled, gradient_norm, within_bounds, iterations) is taken')
        print('    from the export')
    if reexecuted and attempts > 1:
        print('  - the measurements of the other attempts: their outcomes were worked out from')
        print('    the recorded ones')
    print('  - statistical adequacy: whether the model suits the data, whether the')
    print('    parameters can be determined from it, whether the criterion is a sensible one')
    print('  - who made the export and when: no digest covers the author, title, dates and')
    print('    the list of other experiments. Someone who edits the files and recomputes every')
    print('    digest passes level 1. Compare the export evidence_digest with a copy you got')
    print('    from somewhere else')


def main(argv):
    ap = argparse.ArgumentParser(
        description='Re-check the digests of a DIU OS export offline.',
        epilog='Exit codes: 0 all match, 1 mismatch, 2 not everything could be checked.')
    ap.add_argument('manifest', help='manifest of the export (JSON)')
    ap.add_argument('csv', help='time series of the same export (CSV)')
    ap.add_argument('--reexecute', action='store_true',
                    help='also solve the model again (rosenzweig_macarthur only)')
    args = ap.parse_args(argv)

    s = read_manifest(args.manifest)
    module_id = s['module_id']
    if args.reexecute and module_id != REEXECUTABLE:
        raise Unusable('re-execution not supported for %s' % safe(module_id))

    print('DIU OS export re-check')
    print('  manifest : %s' % safe(args.manifest))
    print('  module   : %s' % safe(module_id))
    print('  run      : %s' % safe(s['run']['id']))

    gene = MODULES.get(module_id) if isinstance(module_id, str) else None
    series = params = dt = steps = None
    if gene:
        series = read_series(args.csv, gene)
        print('  csv      : %s (%d rows)' % (safe(args.csv), len(series)))
        grid = s.get('reexecution')
        if grid is None:
            dt, steps = gene['dt'], gene['steps']
            origin = 'fallback: ' + gene['grid_source']
        else:
            dt, steps = grid['dt'], grid['steps']
            origin = 'from export (system.reexecution)'
        if type(dt) not in (int, float) or type(steps) is not int or steps < 0:
            raise Unusable('system.reexecution does not hold a step and a step count')
        print('  dt, steps: %s, %d  [%s]' % (es6_number(dt), steps, origin))
        params, defaulted = resolve_params(s['params'], gene)
        print('  params   : from export (system.params)')
        if defaulted:
            print('             not in the export, gene default used: %s  [%s]' % (
                ', '.join('%s = %s' % (k, es6_number(params[k])) for k in defaulted),
                gene['source']))

    rep = Report()
    check_level_1(rep, s, series, params, dt, steps)
    if args.reexecute:
        check_level_2(rep, s, series, params, dt, steps)
    print_columns(s, gene, series, dt)
    print_bar_source(s)

    print('\nSummary')
    rep.line('Independent digests', 'digest')
    rep.line('Repeat comparisons', 'repeat')
    if args.reexecute:
        rep.line('Re-execution', 'reexecute')
    print_limits(module_id, args.reexecute, bool(s['run'].get('fit')),
                 len(s['spine']['attempts']))

    if rep.failed:
        code, text = 1, 'MISMATCH: ' + '; '.join(rep.failed)
    elif rep.unchecked:
        code, text = 2, 'INCOMPLETE, not checked: ' + '; '.join(rep.unchecked)
    else:
        code, text = 0, 'MATCH'
    print('\nRESULT: %s (exit %d)' % (text, code))
    return code


def cli(argv):
    try:
        return main(argv)
    except Unusable as e:
        reason = str(e)
    except (KeyError, TypeError, AttributeError, IndexError, ValueError, NotHashable,
            ArithmeticError, RecursionError) as e:
        # A malformed manifest must never look like a verdict (Python exits 1 on a crash).
        reason = 'the manifest is malformed (%s: %s)' % (type(e).__name__, e)
    print('CANNOT CHECK: %s (exit 2)' % ascii(reason)[1:-1], file=sys.stderr)
    return 2


if __name__ == '__main__':
    sys.exit(cli(sys.argv[1:]))
