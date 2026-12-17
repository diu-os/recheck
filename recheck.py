#!/usr/bin/env python3
"""LOCAL-E2E-ALL step 3 — offline re-check of export digests. stdlib only.

usage: recheck.py MANIFEST.json TIMESERIES.csv [DATASET.csv]

JCS (RFC 8785): object keys sorted by UTF-16 code units, no whitespace, strings
JSON-escaped (only " \\ and control chars), numbers in ECMAScript Number.toString
form (exponent below 1e-6 and from 1e21), not Python repr.

Inputs taken from outside the export files are printed as such (dt, steps,
dataset numbers).
"""
import csv, decimal, hashlib, json, math, sys


def es6_number(x):
    if isinstance(x, bool):
        raise TypeError
    if isinstance(x, int):
        x = float(x) if abs(x) < 2**53 else x
        if isinstance(x, int):
            return str(x)
    if not math.isfinite(x):
        raise ValueError('non-finite number is not JCS-serialisable')
    if x == 0:
        return '0'
    if x < 0:
        return '-' + es6_number(-x)
    # shortest round-trip digits (same digit string ES6 uses)
    t = decimal.Decimal(repr(x)).normalize().as_tuple()
    digits = ''.join(map(str, t.digits))
    k = len(digits)
    n = t.exponent + k  # value = 0.d1..dk × 10^n
    if k <= n <= 21:
        return digits + '0' * (n - k)
    if 0 < n <= 21:
        return digits[:n] + '.' + digits[n:]
    if -6 < n <= 0:
        return '0.' + '0' * (-n) + digits
    e = n - 1
    sign = '+' if e >= 0 else '-'
    mant = digits[0] + ('.' + digits[1:] if k > 1 else '')
    return f'{mant}e{sign}{abs(e)}'


def es6_string(s):
    out = ['"']
    for ch in s:
        c = ord(ch)
        if ch == '"': out.append('\\"')
        elif ch == '\\': out.append('\\\\')
        elif ch == '\b': out.append('\\b')
        elif ch == '\f': out.append('\\f')
        elif ch == '\n': out.append('\\n')
        elif ch == '\r': out.append('\\r')
        elif ch == '\t': out.append('\\t')
        elif c < 0x20: out.append('\\u%04x' % c)
        else: out.append(ch)
    out.append('"')
    return ''.join(out)


def jcs(v):
    if v is None: return 'null'
    if v is True: return 'true'
    if v is False: return 'false'
    if isinstance(v, (int, float)): return es6_number(v)
    if isinstance(v, str): return es6_string(v)
    if isinstance(v, list): return '[' + ','.join(jcs(x) for x in v) + ']'
    if isinstance(v, dict):
        keys = sorted(v, key=lambda k: k.encode('utf-16-be'))
        return '{' + ','.join(es6_string(k) + ':' + jcs(v[k]) for k in keys) + '}'
    raise TypeError(type(v))


def digest(v):
    return hashlib.sha256(jcs(v).encode('utf-8')).hexdigest()


def self_test():
    cases = {1e-7: '1e-7', 1e-6: '0.000001', 1e21: '1e+21', 1e20: '100000000000000000000',
             0.1: '0.1', 3.0: '3', 50000: '50000', -0.0: '0', 4.08474406009699e-19: '4.08474406009699e-19',
             123456789.125: '123456789.125', 1.5e300: '1.5e+300', 0.030000000000000002: '0.030000000000000002'}
    for x, want in cases.items():
        got = es6_number(x)
        assert got == want, (x, got, want)


def row(label, got, want, missing=''):
    ok = 'совпал' if got == want else 'НЕ совпал'
    print(f'{label:34s} {ok:10s} got={got[:16]}… want={str(want)[:16]}… {missing}')
    return got == want


def main():
    self_test()
    raw = json.load(open(sys.argv[1]))
    m = raw.get('sealed_manifest', raw)  # the UI download wraps the manifest
    s = m['system']
    params = s['params']
    # dt and steps are NOT in the export: they come from the gene (rm.rs RM_DT / RM_STEPS).
    re = s.get('reexecution') or {}
    DT, STEPS = re.get('dt', 0.01), re.get('steps', 50000)  # D-143 §4: from the export when present
    series = []
    with open(sys.argv[2], newline='') as f:
        rd = csv.reader(f)
        hdr = next(rd)
        assert hdr == ['t', 'N', 'P'], hdr
        for t, n, p in rd:
            series.append({'t': float(t), 'n': float(n), 'p': float(p)})
    result = {'series': series, 'params': params, 'dt': DT, 'steps': STEPS}
    print(f'-- {sys.argv[1]}  ({len(series)} rows; dt={DT}, steps={STEPS} from system.reexecution if present, else rm.rs)')
    row('result_digest (= content_hash)', digest(result), s['result_digest'], 'needs dt/steps from gene')
    print(f'{"content_hash == result_digest":34s} {s["content_hash"] == s["result_digest"]}')

    sp = s['spine']
    if sp['criterion'] is not None:
        row('criterion_digest', digest(sp['criterion']), sp['criterion_digest'])
    else:
        print(f'{"criterion_digest":34s} n/a (criterion null, digest {sp["criterion_digest"]})')

    for a in sp['attempts']:
        row(f'attempt {a["id"][:8]} evidence_digest', digest(a['evidence']), a['evidence_digest'])
        ev = a['evidence']
        row(f'attempt {a["id"][:8]} evidence.result', ev['result_digest'], a['result_digest'])
        if ev.get('fit'):
            print(f'{"  evidence.fit.dataset_digest":34s} {ev["fit"]["dataset_digest"]}')

    exp_ev = {'schema': s['evidence']['schema'], 'run_id': s['run']['id'],
              'attempts': [{'run_id': a['id'], 'result_digest': a['result_digest'],
                            'evidence_digest': a['evidence_digest']} for a in sp['attempts']]}
    row('export evidence_digest (D-142)', digest(exp_ev), s['evidence']['evidence_digest'])
    row('run.evidence_digest in attempts', s['run']['evidence_digest'],
        next(a['evidence_digest'] for a in sp['attempts'] if a['id'] == s['run']['id']))

    fit = s['run'].get('fit')
    if fit:
        want = fit['dataset']['content_digest']
        raw = fit['dataset'].get('raw')
        if raw is not None:
            # D-143 §4: the export itself carries the canonical data set.
            row('dataset_digest (from export raw)', digest(raw), want, 'D-143: no outside input')
        if len(sys.argv) > 3:
            # dataset canonical form (datasets.rs canonical_form): {columns, data, row_count}
            cols = json.load(open(sys.argv[3] + '.columns.json'))
            with open(sys.argv[3], newline='') as f:
                rd = csv.reader(f)
                hdr = [h.strip() for h in next(rd)]
                data = {h: [] for h in hdr}
                nrows = 0
                for r in rd:
                    nrows += 1
                    for h, v in zip(hdr, r):
                        data[h].append(float(v))
            row('dataset_digest', digest({'columns': cols, 'data': data, 'row_count': nrows}), want,
                'needs the data set + column spec: neither is in the export')
        else:
            print(f'{"dataset_digest":34s} не проверен: данных датасета в экспорте нет ({want[:16]}…)')


if __name__ == '__main__':
    main()
