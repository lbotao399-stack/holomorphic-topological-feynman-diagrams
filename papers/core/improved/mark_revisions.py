#!/usr/bin/env python3
"""Colour added typeset words in a pdfTeX PDF. Usage: python3 mark_revisions.py old.pdf clean.pdf marked.pdf

Requires Git and PyMuPDF. The two inputs must be the corresponding original
and edited editions. Only text colour operators change. The output is checked
against the entire text and glyph positions in the clean PDF.
"""
from pathlib import Path
import sys, re, subprocess, tempfile, unicodedata
import fitz

literal = rb'\((?:\\[0-7]{1,3}|\\.|[^()\\])*\)'
show = re.compile(rb'\[((?:'+literal+rb'|[0-9. +\r\n-])*)\]\s*TJ|('+literal+rb')\s*Tj', re.S)
strings = re.compile(literal, re.S)
octet = re.compile(rb'\\[0-7]{1,3}|\\.|[^\\]', re.S)

def glyphs(page):
    for span in page.get_texttrace():
        for c, gid, xy, box in span['chars']:
            if gid != -1:
                yield chr(c), xy[0], xy[1], box[2], span['size']

def words(doc):
    tokens, locations = [], []
    for page in doc:
        prev = None
        for j, (ch, x, y, x1, size) in enumerate(glyphs(page)):
            if ch.isspace() or (ch.isdigit() and y > page.rect.height - 50 and abs(x-page.rect.width/2) < 15):
                prev = None
                continue
            if prev and ch.isalnum() and prev[0].isalnum() and abs(y-prev[1]) < .2 and -.16*size < x-prev[2] < .14*size:
                tokens[-1] += ch
                locations[-1][2] = j+1
            else:
                tokens.append(ch)
                locations.append([page.number,j,j+1])
            prev = ch, y, x1
    return [unicodedata.normalize('NFKC', w) for w in tokens], locations

def changed(old, new, front=True):
    if front and 'Introduction' in old[:1800] and 'Introduction' in new[:1800]:
        a, b = old.index('Introduction'), new.index('Introduction')
        yield from changed(old[:a],new[:b],False)
        yield from (i+b for i in changed(old[a:],new[b:],False))
        return
    with tempfile.TemporaryDirectory() as td:
        a, b = [Path(td)/s for s in ['before', 'after']]
        for path, group in [(a,old), (b,new)]:
            path.write_text('\n'.join(group)+'\n')
        diff = subprocess.run(['git','diff','--no-index','--no-ext-diff','--text','--no-color','--diff-algorithm=histogram','-U0',str(a),str(b)],capture_output=True)
        if diff.returncode not in (0,1):
            raise RuntimeError(diff.stderr)
        for first, count in re.findall(rb'^@@ -[\d,]+ \+(\d+)(?:,(\d+))? @@',diff.stdout,re.M):
            yield from range(int(first)-1, int(first)-1+int(count or 1))

def mark(content, flags):
    pos = 0
    def edit(m):
        nonlocal pos
        data = m[1] if m[1] is not None else m[2]
        chunks, buf, start, blue = [], b'', 0, False
        for s in strings.finditer(data):
            buf += data[start:s.start()]
            start = s.end()
            run = b''
            for byte in octet.findall(s[0][1:-1]):
                if bool(flags[pos]) != blue:
                    if run:
                        buf += b'('+run+b')'
                        run = b''
                    if buf:
                        chunks.append((blue,buf))
                        buf = b''
                    blue = not blue
                run += byte
                pos += 1
            buf += b'('+run+b')'
        chunks.append((blue,buf+data[start:]))
        if len(chunks)==1 and not blue:
            return m[0]
        return b' '+b' '.join((b'0 0.19 0.88 rg ['+x+b']TJ 0 g' if on else b'['+x+b']TJ') for on,x in chunks)+b' '
    result = show.sub(edit,content)
    assert pos == len(flags), (pos,len(flags))
    return result

def main(before, clean, output):
    assert Path(output).resolve() not in {Path(clean).resolve(), Path(before).resolve()}
    with fitz.open(before) as old:
        prior = words(old)[0]
    with fitz.open(clean) as current:
        new,loc = words(current)
        flags = [bytearray(sum(1 for _ in glyphs(p))) for p in current]
        for i in changed(prior,new):
            page, first, last = loc[i]
            flags[page][first:last] = b'\x01'*(last-first)
        for n, page in enumerate(current):
            if not any(flags[n]):
                continue
            ref, = page.get_contents()
            current.update_stream(ref,mark(page.read_contents(), flags[n]))
        current.save(output, deflate=True, garbage=3)
    with fitz.open(clean) as a, fitz.open(output) as b:
        assert len(a)==len(b)
        for p,q in zip(a,b):
            assert p.get_text()==q.get_text() and list(glyphs(p))==list(glyphs(q)), p.number+1
            assert len(p.get_links())==len(q.get_links())
        print(output, len(a), 'pages,',sum(map(sum,flags)), 'blue glyphs, all glyph positions and extracted text match')
if __name__=='__main__':
    main(*sys.argv[1:])
