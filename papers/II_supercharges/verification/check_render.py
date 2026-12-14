"""Rebuild the layout and link receipt using PyMuPDF. Run without -O."""
import hashlib
import json
from pathlib import Path
from urllib.parse import unquote

import fitz

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REPO = BASE.parents[1]
PIN = '068531f98672ff3d9a8235421db5c204e925d120'
PREFIX = 'https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/'


def check(name, docs):
    doc = docs[name + '.pdf']
    urls = set()
    internal = external = 0
    words = []
    for page in doc:
        for link in page.get_links():
            if link['kind'] == fitz.LINK_URI:
                url = unquote(link['uri'])
                if url.startswith(PREFIX):
                    urls.add(url)
                continue
            if link['kind'] == fitz.LINK_LAUNCH:
                f, dest = link['file'].split('#nameddest=')
                assert f != name + '.pdf'
                assert 0 <= docs[f].resolve_names()[dest]['page'] < len(docs[f])
                external += 1
                continue
            assert link['kind'] in (fitz.LINK_NAMED, fitz.LINK_GOTO)
            assert 0 <= link['page'] < len(doc)
            internal += 1
        assert page.get_pixmap(matrix=fitz.Matrix(1.6, 1.6)).width > 0
        assert '??' not in page.get_text() and '\ufffd' not in page.get_text()
        extracted = page.get_text('words')
        assert extracted and all(page.rect.contains(fitz.Rect(*w[:4])) for w in extracted)
        words.append(len(extracted))
    return dict(sha256=hashlib.sha256((BASE / (name + '.pdf')).read_bytes()).hexdigest(),
                pages=len(doc), internal_links=internal, cross_document=external,
                github_targets=sorted(urls), words_by_page=words, outside_box=0, unresolved=0)


def main():
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    names = ('main', 'supplement')
    docs = {n + '.pdf': fitz.open(BASE / (n + '.pdf')) for n in names}
    data = {n: check(n, docs) for n in names}
    for info in data.values():
        for url in info['github_targets']:
            if url in {PREFIX + 'tree/main/papers/' + s for s in ('I_circuits','III_holography')}:
                continue
            start = PREFIX + 'blob/' + PIN + '/'
            assert url.startswith(start)
            assert (REPO / url[len(start):].split('#')[0]).is_file()
    print(json.dumps(data, indent=2))


if __name__ == '__main__':
    main()
