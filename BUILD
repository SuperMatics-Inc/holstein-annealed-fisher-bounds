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

The tracked PDF uses only the checked-in TeX, bibliography and vector figures.
Archived preprint: 13 pages. Local revision: 18 pages, 262677 bytes,
SHA-256 af9fc81f03d2fabcf89fb8f08f9b8163ac8a3aa3c9ce5e71be7168a3260a19c2.

All pages were rendered at 2x and visually inspected. No unresolved references
or citations, overfull boxes, badness 10000, or duplicate PDF destinations. The build reports a
Fontconfig environment message and underfull boxes (maximum badness 1642).
