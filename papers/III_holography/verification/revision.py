"""Verify the distributed revision of Paper III with PyMuPDF 1.26.6."""
from pathlib import Path
from urllib.parse import unquote
import hashlib
import json

import fitz

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
ROOT = PAPER.parents[1]
PREFIX = 'https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/'


def load(name):
    return json.loads((HERE / (name + '.json')).read_text())


def check():
    layout, links, build = map(load, ['render-check', 'link-rebuild', 'build'])
    targets = set()
    for name, pages, sections, expected in [('main', 44, 14, 83), ('supplement', 50, 19, 52)]:
        pdf = PAPER / (name + '.pdf')
        assert hashlib.sha256(pdf.read_bytes()).hexdigest() == layout['pdf_sha256'][pdf.name]
        assert pages == layout['pages'][name] == build[name]['pages']
        assert all(v == 0 for k, v in build[name].items() if k not in ('pages', 'underfull'))
        words = 0
        occurrences = 0
        with fitz.open(pdf) as doc:
            assert len(doc) == pages and sum(t[0] == 1 for t in doc.get_toc()) == sections
            for page in doc:
                text = page.get_text()
                assert '??' not in text and '\ufffd' not in text and text.strip()
                for w in page.get_text('words'):
                    assert page.rect.contains(fitz.Rect(*w[:4]))
                    words += 1
                for item in page.get_links():
                    if item['kind'] == fitz.LINK_GOTO:
                        assert 0 <= item['page'] < pages
                    uri = unquote(item.get('uri', ''))
                    if uri.startswith(PREFIX):
                        pin, target = uri[len(PREFIX):].split('/', 1)
                        assert pin == links['pinned_source_commit']
                        path = target.split('#')[0]
                        assert (ROOT / path).is_file(), path
                        targets.add(path)
                        occurrences += 1
        assert occurrences == expected == links['link_counts'][name]
        assert words == layout['layout_check'][name]['extracted_words']
        print(name, pages, 'pages,', words, 'words,', occurrences, 'scientific file links')
    assert len(targets) == links['unique_targets'] == 98
    assert sorted(targets) == links['targets']
    print('All 98 distinct destinations present in this checkout.')


if __name__ == '__main__':
    check()
