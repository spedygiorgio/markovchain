#!/usr/bin/env bash
# LaTeX step of cran-release.yaml: makes sure TinyTeX can typeset the PDF
# manual before R CMD check --as-cran does.
#
# TinyTeX only has the LaTeX packages listed in .github/tinytex-packages.txt
# plus those installed so far, and R CMD check cannot install missing ones
# (it does not go through tinytex::latexmk()). The manual is therefore built
# once with R CMD Rd2pdf from the tarball; any LaTeX file reported missing is
# installed with tinytex::parse_install() and the build is retried. The logs
# are copied to <out dir> so that a remaining LaTeX error can be read from
# the artifact (R CMD check itself only says "LaTeX errors found").
#
# Usage: cran_manual_tex.sh <tarball> <out dir>
set -u
tarball=$1
out=$2
mkdir -p "$out"
# The cached TinyTeX may lack makeindex, which texi2dvi needs for the index
# of the manual ("makeindex failed", seen on R-devel).
if ! command -v makeindex > /dev/null 2>&1; then
  echo "makeindex not found: installing it with tlmgr"
  find "$HOME/.TinyTeX" -name 'makeindex*' 2>/dev/null | head -n 5
  # a cached TinyTeX can be older than the TeX Live repository, and tlmgr
  # then refuses to install anything until it has updated itself
  tlmgr install makeindex || { tlmgr update --self && tlmgr install makeindex; } ||
    echo "::warning::tlmgr could not install makeindex"
  command -v makeindex || echo "::warning::makeindex is still not on the PATH"
fi

work=$(mktemp -d)
tar -xzf "$tarball" -C "$work"
pkg=$(basename "$tarball" | sed 's/_.*$//')

build() {
  (cd "$work" && rm -rf .Rd2pdf* "$pkg-manual.pdf" &&
     R CMD Rd2pdf --no-preview --no-clean --batch \
       --output="$pkg-manual.pdf" "$pkg") > "$out/rd2pdf-$1.out" 2>&1
}

for attempt in 1 2 3; do
  if build "$attempt"; then
    echo "PDF manual built (attempt $attempt)"
    exit 0
  fi
  log=$(find "$work" -path '*.Rd2pdf*' -name 'Rd2.log' | head -n 1)
  if [ -z "$log" ]; then
    echo "::warning::R CMD Rd2pdf failed without a LaTeX log: see $out/rd2pdf-$attempt.out"
    cat "$out/rd2pdf-$attempt.out"
    exit 0
  fi
  cp "$log" "$out/Rd2-$attempt.log"
  missing=$(Rscript -e "cat(tinytex::parse_packages('$log'), sep = ' ')")
  if [ -z "$missing" ]; then
    echo "::warning::the PDF manual has LaTeX errors not due to missing packages: see $out/Rd2-$attempt.log"
    echo "::group::LaTeX errors of the PDF manual"
    echo "--- lines starting with ! in Rd2.log"
    grep -n -B2 -A8 -E '^!|LaTeX Error|Fatal|Emergency' "$log" | head -n 80
    echo "--- R CMD Rd2pdf output without box/font noise"
    grep -v -E '^(Overfull|Underfull)|^\[\]|^\\T1|^ \[\]|^$|pdfTeX warning|^\[[0-9]' "$out/rd2pdf-$attempt.out" | tail -n 60
    echo "--- makeindex by hand on $(dirname "$log")"
    command -v makeindex
    idx=$(dirname "$log")/Rd2.idx
    if [ -f "$idx" ]; then
      wc -l "$idx"
      (cd "$(dirname "$idx")" && makeindex -o "$work/Rd2.ind" -t "$work/Rd2.ilg" Rd2.idx; echo "makeindex exit status $?"; cat "$work/Rd2.ilg")
    else
      echo "no Rd2.idx in $(dirname "$log"): $(find "$(dirname "$log")" -maxdepth 1 | tr '\n' ' ')"
    fi
    echo "::endgroup::"
    exit 0
  fi
  echo "Installing missing LaTeX packages: $missing"
  Rscript -e "tinytex::tlmgr_install(strsplit('$missing', ' ')[[1]])"
done
echo "::warning::the PDF manual still fails after installing missing LaTeX packages"
exit 0
