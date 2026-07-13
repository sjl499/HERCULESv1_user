"""Generate a compact HERCULES code file index from Doxygen XML."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from docutils import nodes
from docutils.parsers.rst import directives
from sphinx.errors import SphinxError
from sphinx.util.docutils import SphinxDirective


_SOURCE_MARKER = "Source_code/"
_COMPOUND_KINDS = {"class", "namespace", "struct"}
_FUNCTION_KIND = "function"
_KIND_ORDER = {
    "class": 0,
    "struct": 1,
    "namespace": 2,
    "function": 3,
}


@dataclass
class CodeItem:
    """One Doxygen item to list under a source file."""

    kind: str
    name: str
    refid: str
    anchor: str | None = None
    brief: str = ""


@dataclass
class CodeFile:
    """A Doxygen source file and the items associated with it."""

    name: str
    refid: str
    items: list[CodeItem] = field(default_factory=list)


def _normalise_text(text: str | None) -> str:
    return re.sub(r"\s+", " ", text or "").strip()


def _element_text(element: ET.Element | None) -> str:
    if element is None:
        return ""
    return _normalise_text("".join(element.itertext()))


def _source_file_name(path: str | None) -> str:
    path = (path or "").replace("\\", "/")
    if _SOURCE_MARKER in path:
        return path.split(_SOURCE_MARKER, 1)[1]
    return Path(path).name


def _parse_xml(path: Path) -> ET.Element:
    try:
        return ET.parse(path).getroot()
    except FileNotFoundError as exc:
        raise SphinxError(f"Doxygen XML file not found: {path}") from exc
    except ET.ParseError as exc:
        raise SphinxError(f"Could not parse Doxygen XML file: {path}") from exc


def _compounddef(xml_dir: Path, refid: str, note_dependency) -> ET.Element | None:
    path = xml_dir / f"{refid}.xml"
    note_dependency(path)
    root = _parse_xml(path)
    return root.find("compounddef")


def _brief(compounddef: ET.Element | None) -> str:
    if compounddef is None:
        return ""
    return _element_text(compounddef.find("briefdescription"))


def _member_anchor(member_id: str | None, owner_refid: str) -> str | None:
    if not member_id:
        return None
    prefix = f"{owner_refid}_1"
    if member_id.startswith(prefix):
        return member_id[len(prefix) :]
    return None


def _member_name(member: ET.Element) -> str:
    return _normalise_text(member.findtext("qualifiedname") or member.findtext("name"))


def _member_target_file(member: ET.Element, default_file: str) -> str:
    location = member.find("location")
    if location is None:
        return default_file
    return _source_file_name(location.get("bodyfile") or location.get("file")) or default_file


def _member_brief(member: ET.Element) -> str:
    return _element_text(member.find("briefdescription"))


def _html_uri(html_base: str, refid: str, anchor: str | None = None) -> str:
    uri = f"{html_base.rstrip('/')}/{refid}.html"
    if anchor:
        uri = f"{uri}#{anchor}"
    return uri


def _add_item(
    files: dict[str, CodeFile],
    target_file: str,
    item: CodeItem,
    seen: set[tuple[str, str, str, str | None]],
) -> None:
    if target_file not in files:
        return
    key = (target_file, item.kind, item.name, item.anchor)
    if key in seen:
        return
    seen.add(key)
    files[target_file].items.append(item)


def _collect_inner_compounds(
    xml_dir: Path,
    file_refid: str,
    source_file: CodeFile,
    files: dict[str, CodeFile],
    seen: set[tuple[str, str, str, str | None]],
    note_dependency,
) -> None:
    compounddef = _compounddef(xml_dir, file_refid, note_dependency)
    if compounddef is None:
        return

    for tag in ("innerclass", "innernamespace"):
        for inner in compounddef.findall(tag):
            refid = inner.get("refid")
            if not refid:
                continue
            inner_compounddef = _compounddef(xml_dir, refid, note_dependency)
            kind = (inner_compounddef.get("kind") if inner_compounddef is not None else None) or (
                "namespace" if tag == "innernamespace" else "class"
            )
            if kind not in _COMPOUND_KINDS:
                continue
            name = _normalise_text(inner.text) or _normalise_text(
                inner_compounddef.findtext("compoundname") if inner_compounddef is not None else ""
            )
            if not name:
                continue
            _add_item(
                files,
                source_file.name,
                CodeItem(kind=kind, name=name, refid=refid, brief=_brief(inner_compounddef)),
                seen,
            )


def _collect_file_functions(
    xml_dir: Path,
    source_file: CodeFile,
    files: dict[str, CodeFile],
    seen: set[tuple[str, str, str, str | None]],
    note_dependency,
) -> None:
    compounddef = _compounddef(xml_dir, source_file.refid, note_dependency)
    if compounddef is None:
        return

    for member in compounddef.findall(".//memberdef"):
        if member.get("kind") != _FUNCTION_KIND:
            continue
        if member.get("static") == "yes":
            continue

        name = _member_name(member)
        if not name or name.startswith("PARSER_"):
            continue

        target_file = _member_target_file(member, source_file.name)
        if target_file != source_file.name and target_file in files:
            continue

        _add_item(
            files,
            target_file,
            CodeItem(
                kind=_FUNCTION_KIND,
                name=name,
                refid=source_file.refid,
                anchor=_member_anchor(member.get("id"), source_file.refid),
                brief=_member_brief(member),
            ),
            seen,
        )


def _collect_compound_functions(
    xml_dir: Path,
    compound_refid: str,
    files: dict[str, CodeFile],
    seen: set[tuple[str, str, str, str | None]],
    note_dependency,
) -> None:
    compounddef = _compounddef(xml_dir, compound_refid, note_dependency)
    if compounddef is None or compounddef.get("kind") not in _COMPOUND_KINDS:
        return

    for member in compounddef.findall(".//memberdef"):
        if member.get("kind") != _FUNCTION_KIND:
            continue
        if member.get("static") == "yes":
            continue

        name = _member_name(member)
        if not name or name.startswith("PARSER_"):
            continue

        target_file = _member_target_file(member, "")
        _add_item(
            files,
            target_file,
            CodeItem(
                kind=_FUNCTION_KIND,
                name=name,
                refid=compound_refid,
                anchor=_member_anchor(member.get("id"), compound_refid),
                brief=_member_brief(member),
            ),
            seen,
        )


def _build_index(xml_dir: Path, note_dependency) -> list[CodeFile]:
    index_path = xml_dir / "index.xml"
    note_dependency(index_path)
    index_root = _parse_xml(index_path)

    file_compounds = [
        compound
        for compound in index_root.findall("compound")
        if compound.get("kind") == "file" and compound.get("refid")
    ]
    files = {
        _source_file_name(compound.findtext("name")): CodeFile(
            name=_source_file_name(compound.findtext("name")),
            refid=compound.get("refid") or "",
        )
        for compound in file_compounds
    }
    seen: set[tuple[str, str, str, str | None]] = set()

    for source_file in files.values():
        _collect_inner_compounds(xml_dir, source_file.refid, source_file, files, seen, note_dependency)
        _collect_file_functions(xml_dir, source_file, files, seen, note_dependency)

    for compound in index_root.findall("compound"):
        refid = compound.get("refid")
        if refid and compound.get("kind") in _COMPOUND_KINDS:
            _collect_compound_functions(xml_dir, refid, files, seen, note_dependency)

    for source_file in files.values():
        source_file.items.sort(key=lambda item: (_KIND_ORDER.get(item.kind, 99), item.name.lower()))

    return sorted(files.values(), key=lambda source_file: source_file.name.lower())


def _link(text: str, refuri: str) -> nodes.reference:
    return nodes.reference("", "", nodes.Text(text), refuri=refuri)


class HerculesCodeIndexDirective(SphinxDirective):
    """Render an automatically generated code file index."""

    has_content = False
    option_spec = {
        "xml-dir": directives.path,
        "html-base": directives.unchanged,
    }

    def _xml_dir(self) -> Path:
        configured = self.options.get("xml-dir") or self.config.hercules_code_index_xml_dir
        if configured:
            return (Path(self.env.srcdir) / configured).resolve()

        project = getattr(self.config, "breathe_default_project", "")
        projects = getattr(self.config, "breathe_projects", {})
        if project and project in projects:
            return Path(projects[project]).resolve()

        raise SphinxError(
            "hercules-code-index needs either :xml-dir:, "
            "hercules_code_index_xml_dir, or a Breathe default project."
        )

    def _note_dependency(self, path: Path) -> None:
        self.env.note_dependency(str(path))

    def run(self) -> list[nodes.Node]:
        xml_dir = self._xml_dir()
        html_base = self.options.get("html-base") or self.config.hercules_code_index_html_base
        code_files = _build_index(xml_dir, self._note_dependency)

        container = nodes.container(classes=["hercules-code-index"])
        definition_list = nodes.definition_list()

        for code_file in code_files:
            item = nodes.definition_list_item()
            term = nodes.term()
            term += _link(code_file.name, _html_uri(html_base, code_file.refid))
            item += term

            definition = nodes.definition()
            if code_file.items:
                bullet_list = nodes.bullet_list()
                for code_item in code_file.items:
                    bullet = nodes.list_item()
                    paragraph = nodes.paragraph()
                    paragraph += nodes.literal("", code_item.kind)
                    paragraph += nodes.Text(" ")
                    paragraph += _link(code_item.name, _html_uri(html_base, code_item.refid, code_item.anchor))
                    if code_item.brief:
                        paragraph += nodes.Text(f" - {code_item.brief}")
                    bullet += paragraph
                    bullet_list += bullet
                definition += bullet_list
            else:
                definition += nodes.paragraph(
                    text="No separate class, namespace, struct, or implementation entries are shown for this file."
                )
            item += definition
            definition_list += item

        container += definition_list
        return [container]


def setup(app):
    app.add_config_value("hercules_code_index_xml_dir", "", "env")
    app.add_config_value("hercules_code_index_html_base", "../../../doxygen_html", "html")
    app.add_directive("hercules-code-index", HerculesCodeIndexDirective)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
