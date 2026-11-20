#!/bin/bash
# Build PyGEL3D documentation
set -euo pipefail

echo "Building PyGEL3D documentation..."

# mkdocs is present even when a required import, such as markdown, is missing.
if ! command -v mkdocs &> /dev/null || ! python3 -c 'import markdown' &> /dev/null
then
    echo "Documentation dependencies are missing. Installing..."
    python3 -m pip install -r doc/docs/requirements.txt
fi

# Build documentation
echo "Building documentation site..."
cd doc && mkdocs build

echo "Documentation built successfully!"
echo "Output is in the doc/site/ directory"
echo ""
echo "To view locally, run: cd doc && mkdocs serve"
echo "To deploy to GitHub Pages, run: cd doc && mkdocs gh-deploy"
