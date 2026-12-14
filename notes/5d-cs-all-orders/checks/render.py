"""Verify every rendered page, internal destination and new archive link."""
from pathlib import Path
import hashlib
import json
from urllib.parse import unquote
import fitz

base=Path(__file__).resolve().parents[1]
doc=fitz.open(base/"paper.pdf")
pin="ee3848cd2730d38c684c04f53b7e5dc96244a690"
prefix="https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/"+pin+"/"
targets={}
internal=0
words=[]
for i,page in enumerate(doc):
    # Rasterize the full page, keeping no images in the evidence tree.
    pix=page.get_pixmap(matrix=fitz.Matrix(1.25,1.25),alpha=False)
    assert not pix.is_unicolor
    txt=page.get_text()
    assert "??" not in txt and "\ufffd" not in txt
    ws=page.get_text("words")
    assert len(ws)>5
    words.append(len(ws))
    for w in ws:
        assert page.rect.contains(fitz.Rect(*w[:4])), (i+1,w)
    for l in page.get_links():
        if l["kind"] in (fitz.LINK_GOTO,fitz.LINK_NAMED):
            assert 0<=l["page"]<len(doc)
            internal+=1
        uri=unquote(l.get("uri",""))
        if uri.startswith(prefix):
            path=uri[len(prefix):]
            targets[path]=hashlib.sha256((base.parents[1]/path).read_bytes()).hexdigest()
assert len(targets)==9 and internal>50
sha=hashlib.sha256((base/"paper.pdf").read_bytes()).hexdigest()
build=json.loads((base/"verification/source-claim-build.json").read_text())
assert len(doc)==build["pages"] and sha==build["pdf_sha256"]
print(json.dumps(dict(date="2026-12-13",pages=len(doc),pdf_sha256=sha,
                      internal_links=internal,extracted_words=words,
                      archive_pin=pin,archive_sha256=targets), indent=2))
