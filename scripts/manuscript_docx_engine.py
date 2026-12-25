#!/usr/bin/env python3
"""
manuscript_docx_engine.py
Pure-stdlib OpenXML (.docx) builder styled to academic publication
specifications (Palatino Linotype, three-line academic
tables, high-DPI embedded figures, inline **bold**, *italic*, ^sup^, ~sub~).
"""
import os
import re
import struct
import xml.etree.ElementTree as ET
import zipfile
from xml.sax.saxutils import escape

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
WP_NS = "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"
A_NS = "http://schemas.openxmlformats.org/drawingml/2006/main"
PIC_NS = "http://schemas.openxmlformats.org/drawingml/2006/picture"

TOKEN_RE = re.compile(r"(\*\*\*.*?\*\*\*|\*\*.*?\*\*|\*[^*]+\*|\^[^^]+\^|~[^~]+~)")


def get_png_size(path):
    with open(path, "rb") as f:
        hdr = f.read(24)
    if hdr[:8] != b"\x89PNG\r\n\x1a\n":
        return (2400, 1800)
    w, h = struct.unpack(">II", hdr[16:24])
    return (w, h)


def format_runs(text, font_size_half_pt=None, base_bold=False, base_italic=False, color=None):
    """Convert inline markdown (***bold-italic***, **bold**, *italic*, ^sup^, ~sub~) into w:r XML."""
    text = text.replace("`", "")
    parts = TOKEN_RE.split(text)
    out = []
    for part in parts:
        if not part:
            continue
        is_b = base_bold
        is_i = base_italic
        vert = None
        raw = part
        if part.startswith("***") and part.endswith("***") and len(part) > 6:
            is_b = True
            is_i = True
            raw = part[3:-3]
        elif part.startswith("**") and part.endswith("**") and len(part) > 4:
            is_b = True
            raw = part[2:-2]
            if "*" in raw or "^" in raw or "~" in raw:
                out.append(format_runs(raw, font_size_half_pt=font_size_half_pt, base_bold=True, base_italic=is_i, color=color))
                continue
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            is_i = True
            raw = part[1:-1]
            if "^" in raw or "~" in raw:
                out.append(format_runs(raw, font_size_half_pt=font_size_half_pt, base_bold=is_b, base_italic=True, color=color))
                continue
        elif part.startswith("^") and part.endswith("^") and len(part) > 2:
            vert = "superscript"
            raw = part[1:-1]
        elif part.startswith("~") and part.endswith("~") and len(part) > 2:
            vert = "subscript"
            raw = part[1:-1]

        rpr = ['<w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype" w:cs="Palatino Linotype"/>']
        if is_b:
            rpr.append("<w:b/><w:bCs/>")
        if is_i:
            rpr.append("<w:i/><w:iCs/>")
        if font_size_half_pt is not None:
            rpr.append(f'<w:sz w:val="{font_size_half_pt}"/><w:szCs w:val="{font_size_half_pt}"/>')
        if color is not None:
            rpr.append(f'<w:color w:val="{color}"/>')
        if vert is not None:
            rpr.append(f'<w:vertAlign w:val="{vert}"/>')

        rpr_xml = "<w:rPr>" + "".join(rpr) + "</w:rPr>"
        escaped = escape(raw)
        out.append(f'<w:r>{rpr_xml}<w:t xml:space="preserve">{escaped}</w:t></w:r>')
    return "".join(out)


class ManuscriptDocument:
    def __init__(self):
        self.body_elements = []
        self.images = []  # list of (rel_id, media_filename, abs_path)
        self._img_counter = 0

    def add_paragraph(
        self,
        text="",
        style="Normal",
        align=None,
        space_before=None,
        space_after=None,
        line_spacing=None,
        first_line_indent=None,
        font_size_pt=None,
        bold=False,
        italic=False,
        color=None,
        keep_with_next=False,
        bottom_rule=False,
    ):
        ppr = [f'<w:pStyle w:val="{style}"/>']
        if keep_with_next:
            ppr.append("<w:keepNext/>")
        if bottom_rule:
            ppr.append(
                '<w:pBdr><w:bottom w:val="single" w:sz="8" w:space="4" w:color="1F4E78"/></w:pBdr>'
            )
        sp_attrs = []
        if space_before is not None:
            sp_attrs.append(f'w:before="{space_before}"')
        if space_after is not None:
            sp_attrs.append(f'w:after="{space_after}"')
        if line_spacing is not None:
            sp_attrs.append(f'w:line="{line_spacing}" w:lineRule="auto"')
        if sp_attrs:
            ppr.append("<w:spacing " + " ".join(sp_attrs) + "/>")
        if first_line_indent is not None:
            ppr.append(f'<w:ind w:firstLine="{first_line_indent}"/>')
        if align is not None:
            ppr.append(f'<w:jc w:val="{align}"/>')

        sz_hp = int(round(font_size_pt * 2)) if font_size_pt is not None else None
        runs_xml = format_runs(text, font_size_half_pt=sz_hp, base_bold=bold, base_italic=italic, color=color)
        p_xml = f"<w:p><w:pPr>{''.join(ppr)}</w:pPr>{runs_xml}</w:p>"
        self.body_elements.append(p_xml)

    def add_heading(self, text, level=1):
        if level == 1:
            self.add_paragraph(
                text,
                style="Heading1",
                align="left",
                space_before=260,
                space_after=110,
                font_size_pt=12.0,
                bold=True,
                color="111111",
                keep_with_next=True,
            )
        elif level == 2:
            self.add_paragraph(
                text,
                style="Heading2",
                align="left",
                space_before=200,
                space_after=80,
                font_size_pt=10.5,
                bold=False,
                italic=True,
                color="111111",
                keep_with_next=True,
            )
        else:
            self.add_paragraph(
                text,
                style="Heading3",
                align="left",
                space_before=150,
                space_after=60,
                font_size_pt=10.0,
                bold=True,
                color="222222",
                keep_with_next=True,
            )

    def add_body(self, text, indent=True):
        self.add_paragraph(
            text,
            style="Normal",
            align="both",
            space_before=0,
            space_after=110,
            line_spacing=276,
            first_line_indent=360 if indent else 0,
            font_size_pt=10.0,
        )

    def add_page_break(self):
        self.body_elements.append('<w:p><w:r><w:br w:type="page"/></w:r></w:p>')

    def add_table(self, caption_title, headers, rows, col_widths_pct=None, footnote=None):
        """Add a formatted academic three-line table with caption above and optional footnote below."""
        self.add_paragraph(
            caption_title,
            style="Caption",
            align="both",
            space_before=180,
            space_after=70,
            line_spacing=252,
            font_size_pt=9.5,
            keep_with_next=True,
        )

        ncols = len(headers)
        total_dxa = 9360  # 6.5 inches on US Letter with 1.0 in margins
        if col_widths_pct is None:
            col_widths_pct = [100.0 / ncols] * ncols
        pct_sum = sum(col_widths_pct)
        col_dxa = [int(round(total_dxa * (w / pct_sum))) for w in col_widths_pct]

        grid_cols = "".join(f'<w:gridCol w:w="{w}"/>' for w in col_dxa)
        tbl_pr = (
            "<w:tblPr>"
            f'<w:tblW w:w="{total_dxa}" w:type="dxa"/>'
            '<w:jc w:val="center"/>'
            "<w:tblBorders>"
            '<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
            '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
            '<w:left w:val="none"/><w:right w:val="none"/>'
            '<w:insideH w:val="none"/><w:insideV w:val="none"/>'
            "</w:tblBorders>"
            "<w:tblCellMar>"
            '<w:top w:w="65" w:type="dxa"/><w:bottom w:w="65" w:type="dxa"/>'
            '<w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/>'
            "</w:tblCellMar>"
            "</w:tblPr>"
        )

        tr_xml_list = []

        # Header row
        hdr_cells = []
        for idx, h_txt in enumerate(headers):
            al = "left" if idx == 0 else "center"
            tc_pr = (
                f'<w:tcPr><w:tcW w:w="{col_dxa[idx]}" w:type="dxa"/>'
                '<w:tcBorders>'
                '<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
                '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
                "</w:tcBorders>"
                '<w:shd w:val="clear" w:color="auto" w:fill="F2F5F9"/>'
                '<w:vAlign w:val="center"/></w:tcPr>'
            )
            runs = format_runs(str(h_txt), font_size_half_pt=17, base_bold=True)
            p = f'<w:p><w:pPr><w:spacing w:before="20" w:after="20" w:line="230" w:lineRule="auto"/><w:jc w:val="{al}"/></w:pPr>{runs}</w:p>'
            hdr_cells.append(f"<w:tc>{tc_pr}{p}</w:tc>")
        tr_xml_list.append(
            f"<w:tr><w:trPr><w:tblHeader/><w:cantSplit/></w:trPr>{''.join(hdr_cells)}</w:tr>"
        )

        # Data rows
        nrows = len(rows)
        for r_i, row in enumerate(rows):
            is_last = r_i == (nrows - 1)
            is_subhdr = len(row) == 1 or (all(str(x) == "" for x in row[1:]) and str(row[0]).startswith("**"))
            cells = []
            for idx in range(ncols):
                val = str(row[idx]) if idx < len(row) else ""
                al = "left" if idx == 0 else "center"
                bdr = ""
                if is_last:
                    bdr = '<w:tcBorders><w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/></w:tcBorders>'
                elif is_subhdr:
                    bdr = '<w:tcBorders><w:top w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/></w:tcBorders>'
                shd = '<w:shd w:val="clear" w:color="auto" w:fill="FAFBFD"/>' if (r_i % 2 == 1 and not is_subhdr) else ""
                tc_pr = f'<w:tcPr><w:tcW w:w="{col_dxa[idx]}" w:type="dxa"/>{bdr}{shd}<w:vAlign w:val="center"/></w:tcPr>'
                runs = format_runs(val, font_size_half_pt=16.5)
                p = f'<w:p><w:pPr><w:spacing w:before="15" w:after="15" w:line="225" w:lineRule="auto"/><w:jc w:val="{al}"/></w:pPr>{runs}</w:p>'
                cells.append(f"<w:tc>{tc_pr}{p}</w:tc>")
            tr_xml_list.append(f"<w:tr><w:trPr><w:cantSplit/></w:trPr>{''.join(cells)}</w:tr>")

        tbl_xml = f"<w:tbl>{tbl_pr}<w:tblGrid>{grid_cols}</w:tblGrid>{''.join(tr_xml_list)}</w:tbl>"
        self.body_elements.append(tbl_xml)

        if footnote:
            self.add_paragraph(
                footnote,
                style="Normal",
                align="both",
                space_before=50,
                space_after=150,
                line_spacing=230,
                font_size_pt=8.5,
                color="333333",
            )
        else:
            self.add_paragraph("", space_before=0, space_after=90)

    def add_figure(self, img_path, caption_text, max_width_in=6.45, max_height_in=7.25):
        if not os.path.exists(img_path):
            raise FileNotFoundError(f"Figure image not found: {img_path}")
        self._img_counter += 1
        idx = self._img_counter
        rel_id = f"rIdImg{idx}"
        media_name = f"figure_{idx}.png"
        self.images.append((rel_id, media_name, img_path))

        px_w, px_h = get_png_size(img_path)
        aspect = px_h / float(px_w)
        w_in = max_width_in
        h_in = w_in * aspect
        if h_in > max_height_in:
            h_in = max_height_in
            w_in = h_in / aspect

        cx = int(round(w_in * 914400))
        cy = int(round(h_in * 914400))

        drawing_xml = (
            "<w:p>"
            '<w:pPr><w:spacing w:before="180" w:after="60"/><w:jc w:val="center"/><w:keepNext/></w:pPr>'
            "<w:r><w:drawing>"
            '<wp:inline distT="0" distB="0" distL="0" distR="0">'
            f'<wp:extent cx="{cx}" cy="{cy}"/>'
            '<wp:effectExtent l="0" t="0" r="0" b="0"/>'
            f'<wp:docPr id="{100 + idx}" name="Figure {idx}"/>'
            "<wp:cNvGraphicFramePr>"
            f'<a:graphicFrameLocks xmlns:a="{A_NS}" noChangeAspect="1"/>'
            "</wp:cNvGraphicFramePr>"
            f'<a:graphic xmlns:a="{A_NS}">'
            f'<a:graphicData uri="{PIC_NS}">'
            f'<pic:pic xmlns:pic="{PIC_NS}">'
            "<pic:nvPicPr>"
            f'<pic:cNvPr id="{200 + idx}" name="{media_name}"/>'
            "<pic:cNvPicPr/>"
            "</pic:nvPicPr>"
            "<pic:blipFill>"
            f'<a:blip r:embed="{rel_id}"/>'
            "<a:stretch><a:fillRect/></a:stretch>"
            "</pic:blipFill>"
            "<pic:spPr>"
            f'<a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
            '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom>'
            "</pic:spPr>"
            "</pic:pic>"
            "</a:graphicData>"
            "</a:graphic>"
            "</wp:inline>"
            "</w:drawing></w:r></w:p>"
        )
        self.body_elements.append(drawing_xml)

        self.add_paragraph(
            caption_text,
            style="Caption",
            align="both",
            space_before=40,
            space_after=170,
            line_spacing=245,
            font_size_pt=9.0,
            color="1A1A1A",
        )

    def save(self, out_path):
        content_types = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Default Extension="png" ContentType="image/png"/>'
            '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
            '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
            '<Override PartName="/word/header1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.header+xml"/>'
            '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>'
            "</Types>"
        )

        root_rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
            "</Relationships>"
        )

        img_rels = "".join(
            f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/{mname}"/>'
            for rid, mname, _ in self.images
        )
        doc_rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            '<Relationship Id="rIdHdr1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/header" Target="header1.xml"/>'
            '<Relationship Id="rIdFtr1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="footer1.xml"/>'
            f"{img_rels}"
            "</Relationships>"
        )

        styles_xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:styles xmlns:w="{W_NS}">'
            "<w:docDefaults>"
            "<w:rPrDefault><w:rPr>"
            '<w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype" w:cs="Palatino Linotype"/>'
            '<w:sz w:val="20"/><w:szCs w:val="20"/>'
            '<w:lang w:val="en-US"/>'
            "</w:rPr></w:rPrDefault>"
            "<w:pPrDefault><w:pPr>"
            '<w:spacing w:after="110" w:line="276" w:lineRule="auto"/>'
            "</w:pPr></w:pPrDefault>"
            "</w:docDefaults>"
            '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>'
            '<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/><w:qFormat/></w:style>'
            '<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/><w:qFormat/></w:style>'
            '<w:style w:type="paragraph" w:styleId="Heading3"><w:name w:val="heading 3"/><w:basedOn w:val="Normal"/><w:qFormat/></w:style>'
            '<w:style w:type="paragraph" w:styleId="Caption"><w:name w:val="caption"/><w:basedOn w:val="Normal"/></w:style>'
            "</w:styles>"
        )

        header1_xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:hdr xmlns:w="{W_NS}">'
            "<w:p>"
            '<w:pPr><w:pBdr><w:bottom w:val="single" w:sz="4" w:space="4" w:color="888888"/></w:pBdr>'
            '<w:spacing w:after="60"/><w:jc w:val="both"/></w:pPr>'
            '<w:r><w:rPr><w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype"/><w:i/><w:sz w:val="17"/><w:color w:val="555555"/></w:rPr>'
            "<w:t>Int. J. Mol. Sci. </w:t></w:r>"
            '<w:r><w:rPr><w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype"/><w:b/><w:sz w:val="17"/><w:color w:val="555555"/></w:rPr>'
            "<w:t>2026</w:t></w:r>"
            '<w:r><w:rPr><w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype"/><w:sz w:val="17"/><w:color w:val="555555"/></w:rPr>'
            "<w:t>, 27, x FOR PEER REVIEW   |   Individual Participant Data Shotgun Metagenomic Meta-Analysis</w:t></w:r>"
            "</w:p></w:hdr>"
        )

        footer1_xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:ftr xmlns:w="{W_NS}">'
            "<w:p>"
            '<w:pPr><w:pBdr><w:top w:val="single" w:sz="4" w:space="4" w:color="CCCCCC"/></w:pBdr>'
            '<w:jc w:val="right"/></w:pPr>'
            '<w:r><w:rPr><w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype"/><w:sz w:val="17"/><w:color w:val="555555"/></w:rPr>'
            '<w:t xml:space="preserve">Page </w:t></w:r>'
            '<w:fldSimple w:instr="PAGE"/>'
            '<w:r><w:rPr><w:rFonts w:ascii="Palatino Linotype" w:hAnsi="Palatino Linotype"/><w:sz w:val="17"/><w:color w:val="555555"/></w:rPr>'
            '<w:t xml:space="preserve"> of </w:t></w:r>'
            '<w:fldSimple w:instr="NUMPAGES"/>'
            "</w:p></w:ftr>"
        )

        sect_pr = (
            "<w:sectPr>"
            '<w:headerReference w:type="default" r:id="rIdHdr1"/>'
            '<w:footerReference w:type="default" r:id="rIdFtr1"/>'
            '<w:pgSz w:w="12240" w:h="15840"/>'
            '<w:pgMar w:top="1296" w:right="1296" w:bottom="1296" w:left="1296" w:header="640" w:footer="640" w:gutter="0"/>'
            "</w:sectPr>"
        )

        doc_xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<w:document xmlns:w="{W_NS}" xmlns:r="{R_NS}" xmlns:wp="{WP_NS}" xmlns:a="{A_NS}" xmlns:pic="{PIC_NS}">'
            f"<w:body>{''.join(self.body_elements)}{sect_pr}</w:body>"
            "</w:document>"
        )

        # Validate every XML part before writing ZIP archive
        for xml_name, xml_payload in [
            ("[Content_Types].xml", content_types),
            ("_rels/.rels", root_rels),
            ("word/_rels/document.xml.rels", doc_rels),
            ("word/styles.xml", styles_xml),
            ("word/header1.xml", header1_xml),
            ("word/footer1.xml", footer1_xml),
            ("word/document.xml", doc_xml),
        ]:
            ET.fromstring(xml_payload.encode("utf-8"))

        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with zipfile.ZipFile(out_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("[Content_Types].xml", content_types)
            zf.writestr("_rels/.rels", root_rels)
            zf.writestr("word/_rels/document.xml.rels", doc_rels)
            zf.writestr("word/styles.xml", styles_xml)
            zf.writestr("word/header1.xml", header1_xml)
            zf.writestr("word/footer1.xml", footer1_xml)
            zf.writestr("word/document.xml", doc_xml)
            for _, mname, img_path in self.images:
                zf.write(img_path, f"word/media/{mname}")