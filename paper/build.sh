#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
python3 flatten.py
for doc in HomometricSets Catalogue; do
    for pass in 1 2; do
        if ! pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=build "$doc.tex" > "build/$doc.$pass.log"; then
            tail -40 "build/$doc.$pass.log"
            exit 1
        fi
    done
    if grep -E 'undefined references|multiply defined|Overfull|Rerun to get cross-references' "build/$doc.log"; then
        exit 1
    fi
    cp "build/$doc.pdf" "$doc.pdf"
    grep 'Output written' "build/$doc.log"
done
