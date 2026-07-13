#!/usr/bin/env bash
# Build the HERCULES Sphinx and Doxygen documentation.

set -euo pipefail

export LC_ALL=C
export LANG=C

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
doc_dir="$(cd "${script_dir}/.." && pwd)"
sphinx_build_dir="${script_dir}/_build"
sphinx_doctree_dir="${script_dir}/.doctrees"
doxygen_build_dir="${script_dir}/doxygen_output"
sphinx_output_dir="${doc_dir}/Sphinx_html"
doxygen_output_dir="${doc_dir}/doxygen_html"

cd "${script_dir}"

for tool in doxygen sphinx-build; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "Error: ${tool} was not found. Activate the hercules-docs environment first." >&2
        exit 127
    fi
done

rm -rf "${sphinx_build_dir}" "${sphinx_doctree_dir}" "${doxygen_build_dir}" "${sphinx_output_dir}" "${doxygen_output_dir}"

echo "Building Doxygen output..."
doxygen Doxyfile

echo "Building Sphinx output..."
sphinx-build -E -b html -n -W -d "${sphinx_doctree_dir}" . "${sphinx_build_dir}"

echo "Copying generated documentation..."
cp -R "${doxygen_build_dir}/html" "${doxygen_output_dir}"
cp -R "${sphinx_build_dir}" "${sphinx_output_dir}"

echo "Documentation built successfully:"
echo "  ${sphinx_output_dir}"
echo "  ${doxygen_output_dir}"
