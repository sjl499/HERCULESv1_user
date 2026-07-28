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


def _tolerance_table(case: object, default_rtol: float, default_atol: float) -> nodes.table:
    """Build an effective output-tolerance table for one regression case."""
    table = nodes.table(classes=["hercules-test-tolerance-table"])
    group = nodes.tgroup(cols=3)
    table += group
    group += nodes.colspec(colwidth=52)
    group += nodes.colspec(colwidth=24)
    group += nodes.colspec(colwidth=24)

    header = nodes.thead()
    header_row = nodes.row()
    for heading in ("Output field or scope", "Relative tolerance", "Absolute tolerance"):
        entry = nodes.entry()
        entry += nodes.paragraph(text=heading)
        header_row += entry
    header += header_row
    group += header

    body = nodes.tbody()
    tolerances = (
        ("All other floating-point fields", default_rtol, default_atol),
        *(
            (tolerance.path, tolerance.rtol, tolerance.atol)
            for tolerance in case.field_tolerances
        ),
    )
    for path, rtol, atol in tolerances:
        row = nodes.row()
        for value in (path, f"{rtol:g}", f"{atol:g}"):
            entry = nodes.entry()
            entry += nodes.paragraph(text=value)
            row += entry
        body += row
    group += body
    return table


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
        default_rtol = getattr(module, "DEFAULT_OUTPUT_RTOL", 1e-8)
        default_atol = getattr(module, "DEFAULT_OUTPUT_ATOL", 1e-10)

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
            definition += nodes.paragraph(text="Output-comparison tolerances:")
            definition += _tolerance_table(
                case,
                case.output_rtol if case.output_rtol is not None else default_rtol,
                case.output_atol if case.output_atol is not None else default_atol,
            )
            if case.comparison_note:
                definition += nodes.paragraph(text=case.comparison_note)
            optional_reference_outputs = set(
                getattr(case, "optional_reference_outputs", ())
            )
            optional_count = len(optional_reference_outputs)
            required_count = len(reference_files) - optional_count
            reference_label = "reference output" if required_count == 1 else "reference outputs"
            reference_text = f"{required_count} required {reference_label}"
            if optional_count:
                optional_label = "boundary output" if optional_count == 1 else "boundary outputs"
                reference_text += f"; {optional_count} optional {optional_label}"
            definition += nodes.paragraph(
                text=f"Input version {case.input_version}; {reference_text}."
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
