#!/bin/bash
# Build the ImPadeNS documentation.
#   ./build_docs.sh          HTML in html/ (call graphs if Graphviz is installed)
#   ./build_docs.sh pdf      also latex/refman.pdf
# Without Graphviz's `dot` the call/caller graphs are switched off instead of
# producing one "dot: not found" error per graph.
set -e
cd "$(dirname "$0")"
command -v doxygen >/dev/null || { echo "doxygen not found"; exit 1; }
if command -v dot >/dev/null; then
    doxygen Doxyfile
else
    echo "Graphviz 'dot' not found: building without call graphs"
    echo "(install it with: sudo apt install graphviz, or conda install -c conda-forge graphviz)"
    { cat Doxyfile; echo "HAVE_DOT = NO"; } | doxygen -
fi
if [ "${1:-}" = "pdf" ]; then
    make -C latex
fi
echo "HTML: $(pwd)/html/index.html"
