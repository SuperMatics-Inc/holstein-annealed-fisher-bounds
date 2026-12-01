Holstein readable revision build record
=======================================

Status: local and unpublished; no new public release.
Entry point: paper/main.tex.
Builder: Tectonic 0.17.0 (D:/dev/tools/tectonic/tectonic.exe).
SOURCE_DATE_EPOCH: 1795996800 (2026-11-30 00:00 UTC).

From the repository root, with Git and Python on PATH:

  work=$(mktemp -d)
  git -C . archive --format=zip -o "$work/head.zip" HEAD
  python -m zipfile -e "$work/head.zip" "$work/tree"
  mkdir "$work/out"
  (cd "$work/tree" && SOURCE_DATE_EPOCH=1795996800 D:/dev/tools/tectonic/tectonic.exe -X compile paper/main.tex --keep-logs --outdir "$work/out")
  cmp "$work/tree/paper/main.pdf" "$work/out/main.pdf"

The tracked PDF was copied from a clean archive build of the source checkpoint
7ca0487042c92e37c1e1fcf3f120510f64a7f8cf. The final archive rebuild uses the same inputs.
Archived preprint: 13 pages. Local revision: 17 pages, 254157 bytes,
SHA-256 b282f51fa5f61be6b2c0ad1e31d277e47e995777f4f711483f0855309bc21db2.

All pages were rendered at 2x and visually inspected. No unresolved references,
overfull boxes, badness 10000, or duplicate PDF destinations. The log reports a
Fontconfig environment message and underfull boxes (maximum badness 1642).
