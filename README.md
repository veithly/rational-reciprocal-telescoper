# Rational Reciprocal Telescoper

A dependency-free, exact Python 3.9+ command-line tool for deciding whether a
finite rational-weighted sum of reciprocals

```text
f(x) = sum w / (x - a)
```

can be written as `g(x+h) - g(x)` for a rational function g and positive rational
step h. A positive answer includes a compressed primitive; a negative answer
includes one obstruction. Both are independently verifiable without expanding
long arithmetic progressions.

## Use

```sh
python3 telescope.py solve examples/telescopes.json > result.json
python3 telescope.py verify examples/telescopes.json result.json
python3 telescope.py solve examples/obstruction.json
python3 -B -m unittest discover -s tests -v
```

Input example:

```json
{"step":"3/2","terms":[{"pole":"-1/2","weight":"2"},{"pole":"4","weight":"-2"}]}
```

Use integers or exact rational strings for steps, poles, and weights. JSON
floats are rejected. Duplicate poles are combined and zeros ignored. Each
input and certificate may be read from a file or `-` for standard input,
but a single invocation cannot read both from standard input. Exit codes
are 0 for a successful solve or accepted certificate, 1 for a rejected
certificate, and 2 for a usage or malformed input error.

Each block in a `"telescopes"` certificate gives `first_pole`, `count`, and
`weight`: it encodes the sum of that weight over `x - first_pole - j*h`
for j in 0 through count-1. An `"obstruction"` certificate gives the orbit's
unique `residue` in [0,h) and its nonzero `total_weight`.

## Why it works

Translation by h moves poles only within the same rational residue class.
Within each class the simple-pole coefficients of `g(x+h)-g(x)` are successive
differences, so their finite sum vanishes. This is necessary even for a
general rational function g: higher-order partial fractions do not contribute
simple-pole coefficients, and polynomial terms introduce no poles.

Conversely, write class poles as `r + h*k` with integer k and order them.
The primitive coefficients are the running sums of the input weights just
to the left of each index. A running sum stays constant between the listed
input poles, yielding a compressed block. A zero final sum ensures finite
support. Checking a block only uses its two boundary terms, at the first
pole minus h and at the last pole, with opposite signs. The negative
certificate needs just the sum over one residue class.

For m listed poles, the solver uses O(m log m) rational operations, apart
from integer bit complexity, with O(m) storage. Verification is linear in
the input and certificate lengths under standard dictionary assumptions.
Neither the solver nor checker iterates over `count`. Tests compare against
an independent exact linear-system oracle and direct evaluation; a test uses
a single primitive block of length 10^700.

MIT licensed. See [LICENSE](LICENSE).
