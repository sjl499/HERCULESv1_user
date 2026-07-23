"""Render the HERCULES regression cases defined for the test runner."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
from types import ModuleType

from docutils import nodes
from docutils.parsers.rst import directives
from sphinx.errors import SphinxError
from sphinx.util.docutils import SphinxDirective


def _load_manifest(path: Path) -> ModuleType:
    module_name = "_hercules_regression_cases"
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise SphinxError(f"Could not load the regression-test manifest: {path}")

    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    try:
        spec.loader.exec_module(module)
    except (OSError, ValueError, TypeError) as exc:
        raise SphinxError(f"Could not read the regression-test manifest: {path}") from exc
    return module


class HerculesTestIndexDirective(SphinxDirective):
    """Render the cases used by the HERCULES regression-test runner."""

    has_content = False
    option_spec = {"manifest": directives.path}

    def _manifest_path(self) -> Path:
        configured = self.options.get("manifest") or self.config.hercules_test_manifest
        return (Path(self.env.srcdir) / configured).resolve()

    def run(self) -> list[nodes.Node]:
        manifest_path = self._manifest_path()
        self.env.note_dependency(str(manifest_path))
        module = _load_manifest(manifest_path)
        cases = getattr(module, "CASES", None)
        if not cases:
            raise SphinxError(f"No regression cases were defined in {manifest_path}")

        container = nodes.container(classes=["hercules-test-index"])
        case_list = nodes.definition_list()

        for case in cases:
            case_path = Path(case.path)
            input_path = case_path / case.input_file
            reference_dir = case_path / "Output_ref"
            reference_files = sorted(path for path in reference_dir.iterdir() if path.is_file())

            self.env.note_dependency(str(input_path))
            for reference_path in reference_files:
                self.env.note_dependency(str(reference_path))

            item = nodes.definition_list_item()
            term = nodes.term()
            term += nodes.literal("", case.name)
            item += term

            definition = nodes.definition()
            definition += nodes.paragraph(text=case.description)
            tolerance_parts = []
            if case.output_rtol is not None:
                tolerance_parts.append(f"relative {case.output_rtol:g}")
            if case.output_atol is not None:
                tolerance_parts.append(f"absolute {case.output_atol:g}")
            if tolerance_parts:
                definition += nodes.paragraph(
                    text="Output comparison tolerance: " + "; ".join(tolerance_parts) + "."
                )
            if case.field_tolerances:
                field_tolerance_parts = [
                    f"{tolerance.path}: relative {tolerance.rtol:g}; absolute {tolerance.atol:g}"
                    for tolerance in case.field_tolerances
                ]
                definition += nodes.paragraph(
                    text="Field-specific output comparison tolerances: "
                    + "; ".join(field_tolerance_parts)
                    + "."
                )
            if case.comparison_note:
                definition += nodes.paragraph(text=case.comparison_note)
            reference_label = "reference output" if len(reference_files) == 1 else "reference outputs"
            definition += nodes.paragraph(
                text=f"Input version {case.input_version}; {len(reference_files)} {reference_label}."
            )
            item += definition
            case_list += item

        container += case_list
        return [container]


def setup(app):
    app.add_config_value(
        "hercules_test_manifest",
        "../../Tests/regression_cases.py",
        "env",
    )
    app.add_directive("hercules-test-index", HerculesTestIndexDirective)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
