# Readable revision record

This is a local, unpublished readability revision, not a new public release. The existing DOI, citation, licence, replay instructions, and scientific scope remain intact.

## Changes

- Added a plain-language opening overview and a results-at-a-glance table with the paper's own status words and locations.
- Added a route schematic showing the proved first-order path and the distinct open/obstruction steps. Source: Theorems 3.1, 3.3, 4.2, and 5.1; Propositions B.1 and B.2; Remark 5.2 in `paper/main.tex`.
- Added a quantitative plot of the proved bound in Theorem 5.1, Eq. (25), over `0 <= Omega/tau <= 2`, using `C_1^phys = 1/24 + zeta(3)/(8 pi^3)`. It is an exact formula evaluation, not measurement or simulation. The generator is `paper/figures/make_figures.py`; the source formula is in `paper/main.tex`.
- Embedded both the route schematic and quantitative plot in the README. Removed an in-plot annotation that crossed the curve; the figure caption and README explicitly identify the plot as a formula evaluation, not data.
- No theorem-like statement or proof environment was changed. The open frequency-linear ceiling and every stated scope limitation remain explicit.

## Build and PDF

Built `paper/main.tex` with Tectonic and rendered all 16 pages headlessly on the Mac. Pages with the table and figures (2 and 8) were inspected at 80 dpi; both figures and the table fit without overlap. The final PDF has 16 pages (baseline: 13) and SHA-256 `0eebe30068f45ca979408c1df352a1e80d0b58d4ea63fbb4a1b24c5d6206c013`.

`main.log` had no undefined-reference/citation matches and no overfull boxes. It retained two underfull paragraph warnings (source lines 386–387 and 509–510); neither affects the table or figures. The figure uses only the exact expression already stated in the paper; the replay was not run.

## Verbatim theorem/proof check

Command (compares the baseline `git show HEAD:paper/main.tex` with the working source, strips TeX comments, removes labels/references, normalizes whitespace, and compares theorem-like blocks as a multiset so moves are allowed):

```sh
python - <<'PY'
from collections import Counter
from pathlib import Path
import re
import subprocess

repo = Path('.')
old = subprocess.run(['git', 'show', 'HEAD:paper/main.tex'], check=True, capture_output=True, text=True).stdout
new = (repo / 'paper/main.tex').read_text(encoding='utf-8')
target = {'theorem', 'lemma', 'proposition', 'corollary', 'conjecture', 'definition', 'remark', 'proof', 'claim'}
token = re.compile(r'\\(begin|end)\s*\{([A-Za-z*@]+)\}')
ref = re.compile(r'\\(?:label|ref|eqref|autoref|cref)\s*\{[^{}]*\}')

def strip_comments(source):
    kept = []
    for line in source.splitlines():
        i = 0
        while i < len(line):
            if line[i] == '%':
                slashes = 0
                j = i - 1
                while j >= 0 and line[j] == '\\':
                    slashes += 1
                    j -= 1
                if slashes % 2 == 0:
                    line = line[:i]
                    break
            i += 1
        kept.append(line)
    return '\n'.join(kept)

def extract(source):
    source = strip_comments(source)
    stack = []
    found = []
    for match in token.finditer(source):
        action, name = match.groups()
        if action == 'begin':
            stack.append((name, match.start()))
        else:
            if not stack:
                raise ValueError(f'unmatched end {name}')
            opened, start = stack.pop()
            if opened != name:
                raise ValueError(f'mismatched environment: {opened} / {name}')
            if name in target:
                block = source[start:match.end()]
                block = ref.sub('', block)
                block = re.sub(r'\s+', ' ', block).strip()
                found.append((name, block))
    if stack:
        raise ValueError(f'unclosed environments: {[name for name, _ in stack]}')
    return Counter(found)

before, after = extract(old), extract(new)
removed = before - after
added = after - before
print(f'theorem-like blocks: old={sum(before.values())}, new={sum(after.values())}')
print(f'normalized multiset diff: {len(removed)} removed, {len(added)} added')
if removed or added:
    print('FAIL')
    raise SystemExit(1)
print('PASS: all theorem-like environments are unchanged after whitespace and label/reference normalization; positions ignored.')
PY
```

Output:

```text
theorem-like blocks: old=18, new=18
normalized multiset diff: 0 removed, 0 added
PASS: all theorem-like environments are unchanged after whitespace and label/reference normalization; positions ignored.
```
