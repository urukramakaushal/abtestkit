# abtestkit 🧪

Everything you need to run a sane A/B test on conversion rates, in one small package with **no dependencies**:

- **`test`**: is the difference real? z-test, confidence interval, and the Bayesian probability that B beats A
- **`size`**: how many visitors do I need *before* I start?
- **`srm`**: did my traffic actually split the way I intended? (a broken split silently ruins results)

```
$ abtestkit test --a 100/1000 --b 120/1000

A/B test result (two-sided z-test, alpha=0.05)

                  visitors  conversions     rate
  A (control)        1,000          100   10.00%
  B (variant)        1,000          120   12.00%

  Difference (B - A): +2.00 pp  (relative +20.0%)
  95% CI for difference: -0.74 pp to +4.74 pp
  z = 1.429    p-value = 0.1529
  Verdict: not statistically significant at alpha=0.05. Either there is no difference or you need more data.

  Bayesian (uniform prior): P(B beats A) = 92.3%
    expected relative lift +20.9%, expected loss if you ship B: 0.047 pp

  Traffic split looks fine (A 50.0% / B 50.0%, SRM p=1.00).
  Tip: fix the sample size up front. Stopping the moment p < 0.05 inflates false positives.
```

```
$ abtestkit size --baseline 0.10 --mde 0.10 --daily 1000

Sample size (95% confidence, 80% power, two-sided)

  Baseline rate:    10.00%
  Rate to detect:   11.00%  (+1.00 pp, relative +10.0%)
  Per variant:      14,751 visitors
  Total (A + B):    29,502 visitors
  Duration:         about 30 day(s) at 1,000 visitors/day
```

```
$ abtestkit srm --a 4000 --b 6000

Sample ratio check: A 4,000 / B 6,000 (expected 5,000 / 5,000)
  z = -20.000   p-value = 5.507e-89
  MISMATCH: traffic did not split as intended. Do not trust the A/B result until this is fixed.
```

## Install
```bash
pip install .
```

## Usage
```bash
abtestkit test --a CONVERSIONS/VISITORS --b CONVERSIONS/VISITORS [--alpha 0.05] [--ratio 0.5] [--json]
abtestkit size --baseline 0.10 --mde 0.10 [--absolute] [--power 0.8] [--daily 1000] [--json]
abtestkit srm  --a 5000 --b 5200 [--ratio 0.5] [--json]
```
- `--mde` is the **relative** lift you care about (`0.10` = +10%). Add `--absolute` to give it in percentage points instead.
- `srm` exits with code `1` on a mismatch, so you can drop it into a data pipeline.

### In Python
```python
from abtestkit import ab_test, bayesian, sample_size, srm_check

ab_test(100, 1000, 120, 1000)["p_value"]          # 0.1529
bayesian(100, 1000, 120, 1000)["prob_b_beats_a"]   # ~0.92
sample_size(0.05, 0.20)["n_per_variant"]           # 8158
```

## Web app
```bash
pip install -r requirements.txt
streamlit run app.py
```
Three tabs (analyse, plan, check split) with a plot of each variant's posterior distribution.

## How it was checked
Besides unit tests against hand calculations, the maths was validated by simulation: at the computed sample sizes the test reached 79 to 80% power (target 80%), kept the false-positive rate near 5%, and the 95% confidence interval covered the true difference 95.2% of the time.

## Limitations
- Two variants, binary outcomes (conversion rates) only.
- The z-test needs reasonable counts; a warning appears when a group has fewer than 10 conversions or non-conversions.
- The Bayesian numbers use a uniform Beta(1,1) prior and are Monte Carlo estimates (fixed seed, so repeatable).
- No sequential testing: don't keep checking the p-value and stop when it dips under 0.05.
- A statistical result doesn't replace a sound experiment design (random assignment, one change at a time, full business cycles).

## Test
```bash
pip install pytest && pytest
```

## Roadmap
- Continuous metrics (t-test, revenue per visitor)
- More than two variants with multiple-comparison correction
- Sequential testing / always-valid p-values
- Custom Beta priors

MIT licensed. Contributions welcome.
