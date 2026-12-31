# Re-check a DIU OS export

A small Python script for anyone who received a result from [DIU OS](https://diu-os.com) and
wants to check it without trusting DIU OS.

**First outside check.** An independent programmer re-ran the export of run 929c47f6 on their
own machine without DIU OS code and got a full MATCH (17 Dec 2026). This confirmed the arithmetic:
these parameters give this R-squared and this verdict. It did not test whether better parameters
exist. They do, in the same domain, with an R-squared of about 0.95 (correction of 31 Dec 2026).

`recheck.py` checks an export of DIU OS on your own computer. It needs no account, no network
and no DIU OS code. You do not need Rust or access to the DIU OS repository.

- One file, standard library only. Any Python **3.8 or newer** — the one already installed is
  fine, there is no need to install 3.8 itself. Tested on 3.8 and 3.12.
- **Level 1** recomputes every digest (SHA-256 fingerprint) in the export from the files. In an
  export of manifest version 4 it also works out, from the CSV and the data, the metrics of every
  series, whether the parameters lie in the domain of the model, and the verdict (PASS, FAIL, ...).
  Version 5 is for a Python gene whose prediction DIU OS judged; see section 6a.
- **Level 2** solves the model again (Rosenzweig-MacArthur or SIR) and compares every number. For
  an export of an older version it works out R-squared and the verdict here.

## 1. What to ask the owner for

The owner downloads both files from the export panel in DIU OS and sends them to you:

1. the **manifest** (`..._manifest.json`): parameters, data set, criterion, digests;
2. the **time series** (`....csv`): the trajectory the model gave.

Ask for the export `evidence_digest` by another route as well (a paper, an e-mail, the owner's
page). It lets you notice that both files were replaced together.

## 2. Run it

Run the commands in `bash` or `sh` (if your shell is fish, type `bash` first).

```
python3 -I recheck.py MANIFEST.json TIMESERIES.csv
python3 -I recheck.py MANIFEST.json TIMESERIES.csv --reexecute
```

The first line is level 1, the second is levels 1 and 2. On Windows write `py` for `python3`.
Both take a few seconds. To try it on a real export, use the files that come with the script:

```
python3 -I recheck.py fixtures/rm_prod_3a0c98e9/manifest.json fixtures/rm_prod_3a0c98e9/timeseries.csv --reexecute
```

## 3. Read the output

| Line | Meaning |
|---|---|
| `[MATCH]` | the recomputed value equals the recorded one |
| `[MISMATCH]` | it does not; both values are printed |
| `r_squared recomputed ... = recorded` | R-squared from the trajectory and the data (section 6). Level 2 for older exports |
| `metrics.... recomputed ... = recorded` | version 4: one number of one series, or of the worst one (section 6) |
| `within_bounds recomputed ... = recorded` | version 4: whether the parameters lie in the domain of the model (section 6) |
| `outcome recomputed ... = recorded` | the verdict from the criterion and these numbers (section 6). Level 2 for older exports |
| `only the code of the gene could report this number` | a Python gene spoke about itself. A bar on `fit.*` or `metrics.*` is not applied; a bar on another output is applied to what the gene reported |
| `spoiled by the gene, no outcome` | version 5: an attempt that ended in an exception, took too long or gave an unusable answer |
| `[NOT CHECKED]` | the export lacks what is needed; the reason follows |
| `criterion bar ... = diu-kernel ...` | where the bar was published; compare the date and the value yourself (section 4) |
| `criterion bar: not checked: ...` | the export does not say where the bar was published; the reason follows |
| `R-squared by column` | each data column on its own, and a WARNING if one misses the bar (section 6) |
| `[NONE]` | the export has no such item, for example no criterion was declared |
| `dt, steps ... [from export ...]` | the time step and step count come from the manifest |
| `dt, steps ... [fallback: ...]` | an older export without them; the script used its own copy |
| `not in the export, gene default used` | the run was sent without this parameter, so the model used its default |

"Independent digests" are separate computations. "Repeat comparisons" only check that the
manifest says the same thing in two places, so they are counted apart.

| Exit code | Meaning |
|---|---|
| 0 | every digest was recomputed and matches |
| 1 | at least one value does not match; the last line names it |
| 2 | nothing failed, but something could not be checked, or the files are unusable, or level 2 was asked for another model |

For a gene on contract v2, `--reexecute` gives 2: the script never runs the code of a gene.

## 4. What a match proves, and what it does not

**Level 1 proves** that the files agree with each other: the CSV, the parameters, the criterion,
the data set and the list of attempts are the ones the digests were computed from. For an export
of manifest version 4 it also proves that the CSV and the data give exactly the recorded metrics,
domain check and outcome.

**Level 2 proves** three more things:

- the equations below, with the parameters in the export, give exactly this CSV;
- this trajectory and the data set in the export give exactly the recorded R-squared;
- the criterion in the export, applied to it, gives the recorded outcome. In the example the
  criterion is `fit.r_squared >= 0.5` and R-squared is 0.199, so the outcome is `FAIL`.

**Was the bar set before the run?** No digest can show this: the times in the export are the
clock of the DIU OS server. For a bar the server sets itself there is an outside witness. The bar
comes from diu-kernel X.Y.Z, published on crates.io before this run. crates.io dates every version
and does not let anyone replace one. The script has no network, so it prints what to compare:

1. the publication date of that version on crates.io with `run.created_at`;
2. the constant in that version (on docs.rs) with the bar in the export.

What is left to trust is `run.created_at` itself. For older exports, the example included, the bar
was set in the server code before this run (not provable from the export). A bar declared by the
author of the experiment has no such witness yet.

These lines never change the result or the exit code.

You do not have to trust the script either: sections 5 to 7 are enough to write your own.

**Neither level proves**

- that the data are right: their values, units and source;
- that the model suits the data, that the parameters can be determined from it, or that the
  criterion is a sensible one;
- that the solver found the best parameters: a FAIL after a fit means that the solver did not find
  parameters that clear the bar, not that none exist;
- that repeating the fit gives the same parameters. The fitting itself is not repeated, so what
  the solver reported about itself (`converged`, `stalled`, `gradient_norm`, `iterations` and, in
  version 4, `termination`) is taken from the export. Before version 4 so is `within_bounds`;
- the measurements of *other* attempts of the same experiment. The script checks that their
  outcomes follow from their recorded measurements, no more;
- what a Python gene of the older contract (v1) computed. Its code is not in the export. For
  contract v2 see section 6a;
- who made the export, and when. No digest covers the author, title, dates or the list of other
  experiments. Someone who edits the files and recomputes every digest passes level 1. This is
  why you ask for `evidence_digest` by another route.

## 5. The model

Rosenzweig-MacArthur predator and prey. N is prey, P is predators, t is time.

```
g     = a*N / (1 + a*h*N)             prey eaten per predator
dN/dt = r*N*(1 - N/K) - g*P
dP/dt = e*g*P - d*P
```

| Name | Meaning | Default |
|---|---|---|
| `r` | prey growth rate | 1 |
| `K` | carrying capacity | 3 |
| `a` | attack rate | 1 |
| `h` | handling time | 0.5 |
| `e` | conversion efficiency | 0.5 |
| `d` | predator death rate | 0.25 |
| `N0` | prey at t = 0 | 1 |
| `P0` | predators at t = 0 | 1 |

A default is used only when `system.params` does not contain the parameter.

**Method.** Classic Runge-Kutta of order 4 with a fixed step, in 64-bit floating point.

- Start: N = `N0`, P = `P0`, t = 0. This is the first row of the CSV.
- Step `dt` = 0.01 and 50 000 steps, so t runs to 500 and the CSV has 50 001 rows. Both numbers
  are in `system.reexecution`.
- With f the right-hand side above and y = (N, P), one step is:

```
k1 = f(y)
k2 = f(y + 0.5*dt*k1)
k3 = f(y + 0.5*dt*k2)
k4 = f(y + dt*k3)
y  = y + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
```

- **Zero rule.** After each full step, N below zero becomes 0, and P below zero becomes 0. The
  values inside a step (k1 to k4) are not changed.
- Time of row i is `i * dt`. It is not a running sum.

**Order of operations.** A digest changes if the last bit of one number changes. To get the same
bits, evaluate from left to right exactly as written:

```
g     = a * N / (1.0 + a * h * N)
dN    = r * N * (1.0 - N / K) - g * P
dP    = e * g * P - d * P
stage : N + 0.5 * dt * k1        (0.5 * dt first, then times k1)
step  : N + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
```

The model uses only + - * /, which IEEE 754 defines to the last bit, so the result should not
depend on the computer. A compiler that merges a multiplication and an addition into one
operation (FMA) can break this. Python does not do that.

**SIR** (Kermack-McKendrick epidemic) is solved by the same method. S is the susceptible, I the
infected and R the recovered fraction. Parameters: `beta` (0.3), `gamma` (0.1), `S0` (0.99), `I0`
(0.01); step 0.01, 16 000 steps, t up to 160.

```
infection = beta * S * I
dS = -infection
dI = infection - gamma * I
R  = 1.0 - S - I              worked out from S and I at every row, not integrated
```

The zero rule applies to S and I.

## 6. The measurement and the verdict

This section is about an export of a **fit**: `system.run.fit` is present.

**Which numbers are compared.** `system.run.fit.dataset` holds the data table (`raw.data`) and the
`binding`, which says which column is the time and which columns are prey (`n`) and predators
(`p`), or for SIR `s` and `i`. Every row and both columns are used, the first row too, with equal weights. The column
units are not converted and measurement uncertainties are not used.

**The model at the time of a data row.** The data time is used as the model time as it stands:
t = 3 in the table is t = 3 in the model. For a data time `t`:

- `x = t / dt`, `i` = x rounded down, and the model value is
  `m = y[i] + (y[i+1] - y[i]) * (x - i)`: a straight line between two steps;
- `t` at or below 0 takes the first value;
- the solution used has `ceil(largest t / dt)` steps: the beginning of the CSV, or, if the data go
  beyond the CSV, the model solved further. At or after its end the last value is taken.

**The overall R-squared** (`fit.r_squared`). One number for prey and predators **together**:

```
mean   = average of all observed values, both columns in one list
ss_res = sum of (model - observed)^2 over all of them
ss_tot = sum of (observed - mean)^2 over all of them
R2     = 1 - ss_res / ss_tot        (0 if ss_tot is 0)
```

1 is a perfect fit, 0 is no better than the single number `mean`, and below 0 is worse than it.
Because the mean is common to both columns, R2 differs from what you get column by column.

**The metrics of version 4** (`metrics`, section 7: evidence schema 2). For each series, with
`residual = model - observed` and `n` rows:

```
sse  = sum of residual^2
rmse = sqrt(sse / n)
r2   = 1 - sse / (sum of (observed - mean of this series)^2)
chi2 = sum of (residual / sigma)^2
```

- `r2` is absent if all observed values of the series are equal: there is nothing to explain.
- `chi2` is there only if the data set declares a standard deviation above 0 for the column
  (`uncertainty` in `raw.columns`).
- `r2_min` is the lowest `r2`, the worst series. If one series has no `r2`, there is no `r2_min`.
- `k` counts what was taken from the data: the fitted parameters and the starting values, which are
  read off the first row (6 + 2 for Rosenzweig-MacArthur, 2 + 2 for SIR). The script checks that
  the starting values are that row.

Why the worst series and not the overall number: see the next paragraph.

**The domain** (`fit.within_bounds`). A gene says where its model holds; outside it the fit is no
measurement. `max` is the largest observed prey value.

| Model | Rule |
|---|---|
| Rosenzweig-MacArthur | `r > 0`, `a > 0`, `d > 0`, `0 < e < 1`, `0 < K <= 10 * max`, `h > 0` and `0.1 <= a * h * max <= 10` |
| SIR | `beta > 0`, `gamma > 0` |

**Column by column.** For a fit of `rosenzweig_macarthur` or `sir` the script also prints the
R-squared of each data column, against that column's own mean, with or without `--reexecute`. If
the overall value clears the bar and a column does not, it prints a WARNING: columns on different
levels can give an overall value near 1 even when the model describes none of them. This is
information for you; it does not change the result or the exit code.

**No tolerance.** DIU OS stores these numbers as computed, without rounding, so the script asks for
the same 64-bit numbers. The models use only + - * /, and the metrics add a square root; IEEE 754
fixes the last bit of each. To get them, add the values one by one, row by row, prey before predators. Do not use
Python's `sum()`: since version 3.12 it corrects rounding errors and may change the last digit.

**The criterion** (`system.spine.criterion`) is a list of conditions. Each has a `metric` (a path
such as `fit.r_squared`), an `op` and a `threshold`:

| `op` | The condition holds if |
|---|---|
| `lt`, `le`, `gt`, `ge` | value <, <=, >, >= threshold |
| `within` | the distance between value and threshold is at most `tolerance` |

**The verdict.** For a fit the first question is whether there is a measurement at all. There is
none if one of these is true, and then the outcome is `INCONCLUSIVE` and the criterion is not read:

- `converged` is not 1;
- `stalled` is 1 and `gradient_norm` is exactly 0: the solver stopped where the model does not
  react to the parameters. Older exports lack these two fields, and then this rule is not used;
- R2 is missing or is not a finite number;
- `within_bounds` is not 1: the parameters left the region the model allows.

A bad R2, even below 0, is a measurement. Then the conditions are read, and the first line that
applies gives the outcome:

| Conditions | Outcome |
|---|---|
| there are none, or no metric is present (absent or null) | `NOT_APPLICABLE` |
| some hold and some do not | `PARTIAL` |
| none holds, at least one does not | `FAIL` |
| one could not be read: the metric is absent or is not a number | `INCONCLUSIVE` |
| all hold | `PASS` |

**Since evidence schema 2** the bar of the platform is on the worst series: `metrics.r2_min >= 0.5`.
A Python gene that returns numbers under `fit` or `metrics` describes itself; DIU OS did not compute
them. They are not among the measurements, so a bar on them finds no number and the outcome is never
`PASS`. In runs of schema 1 such a bar was still applied.

**A run that is not a fit** has no R2. Its criterion reads the result itself (`params`, `dt`,
`steps`), and only the second table applies. Level 2 compares each metric of the criterion with the
new result.

## 6a. A gene on contract v2 (manifest version 5)

The author writes a Python function `simulate(params, t)`. It gets the parameters, the starting
values and the times, never the observations, and returns one value per time for each series. DIU OS
runs it twice in two new containers and computes every number below itself. Whatever else the gene
returns is dropped.

**Declared before the run** (`system.declaration`, its digest is `declaration_digest`): the
criterion, the data set by digest, which column is which series and its standard deviation, the
SHA-256 of the code, every parameter with its `min` and `max`, every starting value, where the
values come from (`params_source`), the reference the author gives for them (`params_reference`: a DOI,
an address or a citation, for `published` and `fitted_other_data` only) and who proposed them.

**What the script works out again:**

- every digest of section 7, and that the declaration, the data, the code and the evidence name
  each other;
- the CSV: `t`, then for each series `<key>_data`, `<key>_prediction` and `<key>_residual`
  (prediction - data);
- `metrics` by the formulas of section 6, series by series in the order of the declaration. The
  times are those of the data; nothing is interpolated;
- `k`: how many starting values were read off the data (`from_data`). `points`: rows times series;
- `within_bounds`: every parameter lies between its `min` and `max`; null is no limit;
- the outcome. It is `INCONCLUSIVE`, and the criterion is not read, if one of these is true; the
  reasons are in `assessment.inconclusive`:

| Reason | Meaning |
|---|---|
| `repeat_differs` | the second run gave another prediction (`repeat_digest` is not `result_digest`) |
| `params_out_of_bounds` | `within_bounds` is false |
| `too_few_points` | `k` is not below `points` |
| `metrics_not_finite` | a squared error is not a finite number; there are no `metrics` then |

Otherwise the second table of section 6 gives the outcome.

- `chi2_reduced` = (sum of `chi2` over the series) / (points - k). It is in the export only if every
  series has a standard deviation and the values did not come from these data.

**An attempt the gene spoiled** (an exception, more than 5 seconds, NaN, a wrong length, a missing or
an extra series) stays in the list of attempts with `failure` and without an outcome. This is also
done for the older contract.

**What it does not show:**

- that this code gives this prediction. The script does not run it, and that the two runs of DIU OS
  agreed is the word of DIU OS;
- where the parameters come from. That is the author's word, the reference included; the script
  prints it and does not look it up. If they were fitted to these data or
  the source is unknown, the export says "this is not a forecast";
- whether the data are written inside the code. With `code.disclosure` = `full` the code is in
  `system.code.source` and you can read it. With `hash_only` nobody but the author can;
- that the bar was declared before the run. `system.timestamps` has room for timestamps from
  outside; it is empty today, and no digest covers it;
- PASS means that this model met this bar on these data, not that the model is right.

## 7. The digests

A digest is computed in two steps:

1. write the object as canonical JSON (JCS, RFC 8785) in UTF-8, with no newline at the end;
2. take SHA-256 of these bytes and write it as 64 lowercase hex digits.

Canonical JSON here means:

- no spaces or line breaks; object members are sorted by the UTF-16 units of their names; lists
  keep their order;
- numbers are printed as JavaScript prints them: the shortest digits that read back as the same
  64-bit number. 30.0 is `30`, minus zero is `0`, 0.000001 is `0.000001`, 0.0000001 is `1e-7`,
  10^21 is `1e+21`;
- whole numbers without a decimal point that fit in 64 bits are printed digit for digit. Beyond
  2^53 this differs from the RFC, which rounds them to a 64-bit floating-point number;
- in strings only `"`, `\` and control characters below U+0020 are escaped;
- infinity and "not a number" are not allowed.

| Digest | Where it is recorded | The object that is hashed |
|---|---|---|
| `content_hash` (same as `result_digest`) | `system` | `{series, params, dt, steps}` |
| `criterion_digest` | `system.spine` | `system.spine.criterion` as it stands |
| run `evidence_digest` | each item of `system.spine.attempts` | the `evidence` object of that attempt |
| export `evidence_digest` | `system.evidence` | `{schema, run_id, attempts}` |
| `dataset_digest` | `system.run.fit.dataset.content_digest` | `system.run.fit.dataset.raw`: `{columns, data, row_count}` |
| `content_hash`, contract v2 | `system` | `system.prediction`: `{t, series}` |
| `declaration_digest` | `system` | `system.declaration` as it stands |
| `dataset_digest`, contract v2 | `system.dataset.content_digest` | `system.dataset.raw` |

`system.code.sha256` is the SHA-256 of the code itself, in UTF-8, not of a JSON string.

In detail:

- **`content_hash`**: `series` is the list of CSV rows as objects. The keys are lower case:
  `{"t": ..., "n": ..., "p": ...}` for this model. `params` holds all eight parameters, defaults
  included. `dt` and `steps` are the numbers from `system.reexecution`.
- **run `evidence_digest`**: the object holds `schema` (`diu.evidence/1` or `/2`), `module_id`,
  `engine_ref`, `params`, `result_digest`, `criterion_digest`, `measurements`,
  `criterion_outcome` and `fit` (data set digest, column binding and starting point, or null).
  In schema 2 `params` holds every parameter, `measurements` of a fit also hold `metrics` and
  `fit.termination` (why the solver stopped). One experiment can hold attempts of both schemas.
  Schema 3 (contract v2, and attempts a gene of either contract spoiled) holds `schema`,
  `module_id`, `engine_ref`, `contract`, `params`, `result_digest`, `criterion_digest`,
  `declaration_digest`, `environment` (image and library versions), `assessment`, `measurements`,
  `criterion_outcome`, `failure` and `fit` (always null). What does not apply is null.
- **export `evidence_digest`**: `schema` is `diu.export-evidence/1`, `run_id` is `system.run.id`,
  and `attempts` is the list of `{run_id, result_digest, evidence_digest}` in the order of
  `system.spine.attempts`. So no attempt of the experiment can be added or hidden.

You can check one digest without the script. This is the criterion of the example export:

```
printf '%s' '{"all":[{"metric":"fit.r_squared","op":"ge","threshold":0.5}]}' | sha256sum
a22c5d864186efcf207f677f7eb461e66cc0d93d4f3a6f524e8aec44e55e487f
```

And this is the bar of the platform since version 4:

```
printf '%s' '{"all":[{"metric":"metrics.r2_min","op":"ge","threshold":0.5}]}' | sha256sum
4f7b89399d5faa612b139c8bfea708820bc7161b399969124bfbd5d062af21e1
```

## 8. `engine_ref` points to a closed repository

`engine_ref` looks like `diu_simulation_engine@8d49279`. The part after `@` is a commit of the
DIU OS repository, which is private, so a link to it gives you 404. It is only a label: two
exports with the same label were computed by the same build.

You do not need that code. Everything the numbers depend on is in sections 5 to 7, and level 2
gets the same bits without it.

## 9. Where each rule comes from

For readers who do have the source. The first two files are also public, in
[`diu-os/diu-kernel`](https://github.com/diu-os/diu-kernel) (there without the `kernel/` prefix).

| In `recheck.py` | Function it follows |
|---|---|
| `digest`, `jcs` | `kernel/src/digest.rs` `canonical_digest` (library `serde_jcs` 0.1.0) |
| the criterion as hashed | `kernel/src/criterion.rs` `CriterionSet::digest` |
| `rm_derivatives` | `apps/api-gateway/src/routes/rm.rs` `holling_type_ii`, `logistic_growth`, `rm_derivatives` |
| `rm_simulate` | `rm.rs` `simulate` (RK4 and the zero rule) |
| `build_result` | `build_result` in `rm.rs`, `sir.rs`, `seir.rs`, `dst.rs` |
| `resolve_params` | `params_from_manifest` in the same four files |
| step and step count | `RM_DT`, `RM_STEPS` in `rm.rs`, and the same in the others |
| `sir_simulate` | `sir.rs` `simulate`, `sir_derivatives` |
| `fitted_data`, `fit_horizon`, `predictions` | `fit.rs` `bind_data`, `fit_steps`, `predict` |
| `pooled_r_squared` | `apps/api-gateway/src/fitting/metrics.rs` `pooled` |
| `series_metrics`, `fit_metrics` | `fitting/metrics.rs` `series`, `record` |
| `in_domain` | `kernel/src/fit_domain.rs` `check_point`; the rules are `fit_domain` in the `MANIFEST` of `rm.rs`, `sir.rs` |
| `is_server_metric` | `evidence.rs` `is_server_metric` |
| `interpolate` | `fit.rs` `interpolate_grid` |
| `r_squared`, `columns_r_squared` | `fitting/metrics.rs` `series_r_squared`; `fit.rs` `predict` |
| `r_squared` stored unrounded | `fit.rs` `fit_measurements` |
| `condition_holds` | `kernel/src/criterion.rs` `Criterion::verdict` |
| `fit_is_measured` | `kernel/src/criterion.rs` `fit_no_measurement` |
| `expected_outcome` | `kernel/src/criterion.rs` `evaluate_fit`, `evaluate`; `evidence.rs` `expected_outcome` |
| a run that is not a fit | `evidence.rs` `measurements_for` |
| run evidence | `evidence.rs` `run_evidence` |
| `export_evidence` | `evidence.rs` `export_evidence`, `export_attempt` |
| the data set as hashed | `datasets.rs` `canonical_form` |
| `read_series` | `exports.rs` `download_timeseries_csv` |
| `read_predictions` | `export_declared.rs` `csv` |
| `declared_outcome` | `evidence.rs` `declared_outcome` |
| `declared_metrics` | `declared_run.rs` `measure`; `fitting/metrics.rs` `record` |
| `within` | `declared.rs` `within_bounds` |

## 10. Which exports are supported

| Module | Level 1 | Level 2 |
|---|---|---|
| `rosenzweig_macarthur`, `sir` | yes | yes |
| `seir_latent`, `burton_dst` | yes | no (exit 2) |
| a Python gene on contract v2 | yes | no (exit 2) |
| others | all digests except `content_hash` (exit 2) | no (exit 2) |

Manifest versions 2, 3, 4 and 5. Version 3 (since D-145) adds who declared the bar and where it was
published; every digest is computed as in version 2. Version 4 (since D-147) adds the metrics of
every series, why the solver stopped and the evidence schema of each attempt. Version 5 (since D-147,
contract v2) is used only for an experiment on a gene of contract v2, or with an attempt that a gene
spoiled; all others stay at version 4. An older copy of this script refuses a version it does not
know with exit code 2: take the current one. Exports of a fit sealed before mid-December 2026 do not contain the data
set, so `dataset_digest` (and, at level 2, R-squared and the outcome) cannot be checked and the
exit code is 2. The same happens if the data times need more than 1 000 000 steps.

## 11. Files

- `recheck.py`: the script. It is all you need.
- `fixtures/rm_prod_3a0c98e9`: a real export from diu-os.com, a fit to the Hudson Bay hare and
  lynx data. Its FAIL describes the solver, not the model: see the correction at the top. The author's name was replaced with "Test Author"; no digest covers it.
- `fixtures/rm_hudson_bay_local`, `fixtures/sir_local`: exports from a test server.
- `fixtures/sir_noise_local`: SIR fitted to random noise on a test server. The overall R-squared
  passes the bar and no column does.
- `fixtures/rm_v4_local`, `fixtures/sir_v4_local`: version 4, written by the tests of the server.
  The Hudson Bay fit under the platform's bar (FAIL), and SIR with noise under the author's (PASS).
- `fixtures/sir_v4_mixed_local`: version 4, an old and a new attempt in one experiment.
- `fixtures/logistic_v5_full_local`, `fixtures/logistic_v5_hash_only_local`: version 5, logistic growth
  on contract v2. The first discloses the code and lists two spoiled attempts; the second withholds
  the code, and its parameters were fitted to the same data.
- `fixtures/*.json`: small test vectors. `r_squared_vectors.json` and `outcome_vectors.json` cover
  the cases of section 6 and can test a script of your own.
- `test_recheck.py`: the tests. Run `python3 -I test_recheck.py -v`.
- `LICENSE`: Apache-2.0.

## 12. Source and licence

This repository, [`github.com/diu-os/recheck`](https://github.com/diu-os/recheck), is a mirror of
the folder `tools/recheck` of the private DIU OS repository. Changes are made there and pushed
here, so a pull request here is read but not merged directly. Licence: Apache-2.0, see `LICENSE`.
