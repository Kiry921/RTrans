"""Minimal dependency-free DOCX writer for generated publication Methods.

The writer emits a small but valid OOXML WordprocessingML package (``.docx``)
using only the Python standard library (``zipfile`` + XML strings).  It
supports the block structure produced by :mod:`publication`:

* headings (levels 1-4),
* paragraphs,
* bullet items,
* simple tables (header row + data rows).

No external Python package (python-docx, pandoc, LibreOffice) is required, so
publication material generation is reproducible in minimal/CI environments and
can be verified locally by inspecting the zip/XML.
"""
from __future__ import annotations

import zipfile
from pathlib import Path
from xml.sax.saxutils import escape


_NS_W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
_NS_R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_FIXED_ZIP_TIME = (2020, 1, 1, 0, 0, 0)


def _xml_text(text) -> str:
    if text is None:
        return ""
    s = str(text)
    s = s.replace("\r\n", "\n").replace("\r", "\n")
    return escape(s)


def _run_xml(text, bold=False) -> str:
    """One w:r run; newlines inside text become w:br elements."""
    txt = _xml_text(text)
    props = "<w:rPr><w:b/></w:rPr>" if bold else ""
    parts = txt.split("\n")
    inner = []
    for idx, part in enumerate(parts):
        if idx:
            inner.append("<w:br/>")
        inner.append(f'<w:t xml:space="preserve">{part}</w:t>')
    return f"<w:r>{props}{''.join(inner)}</w:r>"


def _paragraph_xml(text="", style=None, bold=False) -> str:
    ppr = f'<w:pPr><w:pStyle w:val="{style}"/></w:pPr>' if style else ""
    return f"<w:p>{ppr}{_run_xml(text, bold=bold)}</w:p>"


def _table_xml(headers, rows) -> str:
    """Render a word table with header formatting and basic borders."""
    headers = [str(h) for h in (headers or [])]
    rows = list(rows or [])
    if not headers and not rows:
        return ""
    ncols = max([len(headers)] + [len(r) for r in rows]) if rows else len(headers)
    if ncols <= 0:
        return ""
    if not headers:
        headers = [""] * ncols
    headers = list(headers) + [""] * (ncols - len(headers))
    grid = "".join(f'<w:gridCol w:w="{max(1, 9000 // ncols)}"/>' for _ in range(ncols))
    border = (
        '<w:tblBorders>'
        '<w:top w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
        '<w:left w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
        '<w:bottom w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
        '<w:right w:val="single" w:sz="4" w:space="0" w:color="808080"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D0D0D0"/>'
        '<w:insideV w:val="single" w:sz="4" w:space="0" w:color="D0D0D0"/>'
        '</w:tblBorders>'
    )
    xml = [
        "<w:tbl>",
        f"<w:tblPr><w:tblStyle w:val=\"TableGrid\"/>{border}</w:tblPr>",
        f"<w:tblGrid>{grid}</w:tblGrid>",
    ]

    def row_xml(cells, header=False):
        out = ["<w:tr>"]
        if header:
            out.append("<w:trPr><w:tblHeader/></w:trPr>")
        for cell in list(cells) + [""] * (ncols - len(cells)):
            out.append(
                "<w:tc><w:tcPr><w:tcW w:w=\"0\" w:type=\"auto\"/></w:tcPr>"
                f"{_paragraph_xml(cell, style=None, bold=header)}</w:tc>"
            )
        out.append("</w:tr>")
        return "".join(out)

    xml.append(row_xml(headers, header=True))
    for row in rows:
        row_cells = list(row) if isinstance(row, (list, tuple)) else [row]
        xml.append(row_xml([str(c) for c in row_cells], header=False))
    xml.append("</w:tbl>")
    return "".join(xml)


def render_document_xml(blocks) -> str:
    """Render publication blocks to ``word/document.xml`` content."""
    body = []
    for block in blocks or []:
        if not isinstance(block, dict):
            continue
        kind = block.get("type")
        if kind == "heading":
            level = int(block.get("level", 1) or 1)
            level = min(max(level, 1), 4)
            body.append(
                _paragraph_xml(block.get("text", ""), style=f"Heading{level}")
            )
        elif kind == "paragraph":
            body.append(_paragraph_xml(block.get("text", ""), style="Normal"))
        elif kind == "bullet":
            items = block.get("items")
            if items is None:
                items = [block.get("text", "")]
            for item in items:
                body.append(
                    _paragraph_xml("• " + str(item), style="Normal")
                )
        elif kind == "table":
            tbl = _table_xml(block.get("headers"), block.get("rows"))
            if tbl:
                body.append(tbl)
    if not body:
        body.append(_paragraph_xml("", style="Normal"))
    sect = (
        '<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>'
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" '
        'w:header="708" w:footer="708" w:gutter="0"/></w:sectPr>'
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        f'<w:document xmlns:w="{_NS_W}" xmlns:r="{_NS_R}">'
        f"<w:body>{''.join(body)}{sect}</w:body></w:document>"
    )


def _styles_xml() -> str:
    def heading(level, size):
        return (
            f'<w:style w:type="paragraph" w:styleId="Heading{level}">'
            f'<w:name w:val="heading {level}"/>'
            '<w:basedOn w:val="Normal"/><w:next w:val="Normal"/>'
            '<w:pPr><w:keepNext/><w:spacing w:before="240" w:after="120"/>'
            '<w:outlineLvl w:val="%d"/></w:pPr>'
            '<w:rPr><w:b/><w:sz w:val="%d"/></w:rPr></w:style>'
        ) % (level - 1, size)

    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        f'<w:styles xmlns:w="{_NS_W}">'
        '<w:docDefaults><w:rPrDefault><w:rPr>'
        '<w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri"/>'
        '<w:sz w:val="22"/></w:rPr></w:rPrDefault>'
        '<w:pPrDefault><w:pPr><w:spacing w:after="120"/></w:pPr></w:pPrDefault>'
        '</w:docDefaults>'
        '<w:style w:type="paragraph" w:default="1" w:styleId="Normal">'
        '<w:name w:val="Normal"/></w:style>'
        + heading(1, 36) + heading(2, 30) + heading(3, 26) + heading(4, 24)
        + '<w:style w:type="table" w:styleId="TableGrid">'
        '<w:name w:val="Table Grid"/></w:style>'
        '</w:styles>'
    )


def _content_types_xml() -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" '
        'ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/word/document.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
        '<Override PartName="/word/styles.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
        '</Types>'
    )


def _root_rels_xml() -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="word/document.xml"/>'
        '</Relationships>'
    )


def _document_rels_xml() -> str:
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
        'Target="styles.xml"/>'
        '</Relationships>'
    )


def _write_zip_entry(zf: zipfile.ZipFile, name: str, data: str) -> None:
    info = zipfile.ZipInfo(name, date_time=_FIXED_ZIP_TIME)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = 0o644 << 16
    zf.writestr(info, data.encode("utf-8"))


def write_docx(path, blocks) -> str:
    """Write a valid DOCX package from publication blocks; return path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp.{id(blocks)}")
    try:
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            _write_zip_entry(zf, "[Content_Types].xml", _content_types_xml())
            _write_zip_entry(zf, "_rels/.rels", _root_rels_xml())
            _write_zip_entry(zf, "word/document.xml", render_document_xml(blocks))
            _write_zip_entry(zf, "word/styles.xml", _styles_xml())
            _write_zip_entry(zf, "word/_rels/document.xml.rels",
                             _document_rels_xml())
        tmp.replace(path)
    finally:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
    return str(path)


def read_docx_text(path) -> str:
    """Extract visible text from a generated DOCX (helper for checks/tests)."""
    import xml.etree.ElementTree as ET

    with zipfile.ZipFile(path, "r") as zf:
        xml = zf.read("word/document.xml")
    root = ET.fromstring(xml)
    ns = {"w": _NS_W}
    chunks = []
    for node in root.iter():
        if node.tag == f"{{{_NS_W}}}t" and node.text:
            chunks.append(node.text)
        elif node.tag == f"{{{_NS_W}}}p":
            chunks.append("\n")
    return "".join(chunks)
