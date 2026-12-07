#!/usr/bin/env python3
"""SFTP upload and remote registration/startup of THIS reader on https://reader.43-129-223-78.sslip.io/ using
CloudDeployment/venv (modelled on holomorphic-twist-lecture-reader/sync_to_cloud.py).

Run with the CloudDeployment interpreter:
  "$HOME/Library/Application Support/AcademicAudio/CloudDeployment/venv/bin/python" sync_to_cloud.py

- Duplicate check first: the remote target directory or any catalog row with this id or document id must either be
  absent, or be this very reader with the same document SHA-256.
- Remote runtime/speech configuration comes from the established remote-voice-config.json (as in the lecture script).
- The Library category is set to CATEGORY (metadata only; the manuscript is not touched).
- Read-back: SHA-256 of the saved document, the narration plans, formula readings and every figure on the server, and
  the bytes actually served by the started remote reader on its loopback port.
- Writes qa/hosted-sync.json. Prints no credentials.
"""
from __future__ import annotations
import hashlib, io, json, os, shlex, subprocess, sys, tarfile, time
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
READER = PROJECT / "notion-reader"
IDENTITY = "__IDENTITY__"
CATEGORY = "Holomorphic–topological Feynman diagrams · Papers I–III"
GATEWAY = "https://reader.43-129-223-78.sslip.io"
assert hashlib.sha256(str(READER.resolve()).encode()).hexdigest()[:16] == IDENTITY, "catalog id does not match this folder"

saved_path = READER / "data/document.json"
digest = hashlib.sha256(saved_path.read_bytes()).hexdigest()
saved_state = json.loads(saved_path.read_text())
doc_id = saved_state["document"]["id"]
title = saved_state["document"]["title"]
blocks = saved_state["document"]["blocks"]
checked = {str(p.relative_to(PROJECT)): hashlib.sha256(p.read_bytes()).hexdigest()
           for p in sorted([READER / "app/narration-plans.json", READER / "authoring/formula-readings.json",
                            *(READER / "figures").glob("*")]) if p.is_file()}
plans_path = READER / "app/narration-plans.json"
plans = len(json.loads(plans_path.read_text()).get("plans", [])) if plans_path.is_file() else 0

CONTROL = Path.home() / "Library/Application Support/AcademicAudio/CloudDeployment"
sys.path.insert(0, str(CONTROL))
from remote import connect  # noqa: E402


def remote_py(client, code: str) -> str:
    _, out, err = client.exec_command("/srv/reader/venv/bin/python -c " + shlex.quote(code), timeout=120)
    result = out.read().decode()
    error = err.read().decode()
    if out.channel.recv_exit_status():
        raise RuntimeError(result + error)
    return result


remote_cfg = json.loads(Path(os.environ["READER_REMOTE_VOICE_CONFIG"]).read_text())
runtime_remote = dict(remote_cfg["runtime"])
runtime_remote.update(voice="af_heart", lang="en-us", speed=0.95)
speech_remote = remote_cfg["speech"]

pre = f"""import os, sys, json, hashlib, socket
from pathlib import Path
os.environ['READER_LIBRARY_STATE'] = '/srv/reader/state'
sys.path.insert(0, '/srv/reader/library')
import server
target = Path('/srv/reader/projects/{IDENTITY}')
"""

with connect() as client:
    check = json.loads(remote_py(client, pre + f"""
with server.database() as db:
    rows = [dict(r) for r in db.execute('SELECT id, doc_id, root FROM readers WHERE id=? OR doc_id=?', ({IDENTITY!r}, {doc_id!r}))]
if target.exists():
    p = target / 'notion-reader/data/document.json'
    print(json.dumps({{'exists': True, 'same': hashlib.sha256(p.read_bytes()).hexdigest() == {digest!r},
                      'docId': json.loads(p.read_text())['document']['id'], 'rows': rows}}))
else:
    assert not rows, 'Duplicate identity: ' + json.dumps(rows)
    print(json.dumps({{'exists': False, 'rows': rows}}))
"""))
    if check["exists"]:
        assert check["same"] and check["docId"] == doc_id, f"Unexpected existing remote target: {check}"
        assert all(r["id"] == IDENTITY and r["doc_id"] == doc_id for r in check["rows"]), f"Duplicate identity: {check}"
        print("Cloud target already present with matching SHA-256.", flush=True)
    else:
        archive = PROJECT / f"{IDENTITY}-deployment.tar.gz"
        replacements = {"qa/runtime.json": runtime_remote, "notion-reader/app/speech-service.json": speech_remote}
        with tarfile.open(archive, "w:gz") as tar:
            for f in sorted(PROJECT.rglob("*")):
                rel = f.relative_to(PROJECT)
                if (not f.is_file() or f.is_symlink() or f == archive or "__pycache__" in rel.parts or "node_modules" in rel.parts
                        or "backups" in rel.parts or str(rel) in replacements):
                    continue
                tar.add(f, arcname=str(rel), recursive=False)
            for name, val in replacements.items():
                blob = json.dumps(val, ensure_ascii=False, indent=2).encode()
                info = tarfile.TarInfo(name); info.size = len(blob); info.mode = 0o640
                tar.addfile(info, io.BytesIO(blob))
        assert hashlib.sha256(saved_path.read_bytes()).hexdigest() == digest
        dest_tar = f"/srv/reader/{IDENTITY}-import.tar.gz"
        with client.open_sftp() as sftp:
            sftp.put(str(archive), dest_tar)
        archive.unlink()
        receipt = json.loads(remote_py(client, pre + f"""
import tarfile, tempfile
assert not target.exists()
staging = Path(tempfile.mkdtemp(prefix='.incoming-{IDENTITY}-', dir='/srv/reader/projects'))
with tarfile.open({dest_tar!r}, 'r:gz') as archive:
    archive.extractall(staging, filter='data')
assert hashlib.sha256((staging / 'notion-reader/data/document.json').read_bytes()).hexdigest() == {digest!r}
staging.rename(target)
item = server.inspect(target / 'notion-reader', 'reader')
item.update(id={IDENTITY!r}, category={CATEGORY!r})
server.upsert(item)
assert server.get_reader({IDENTITY!r})['doc_id'] == {doc_id!r}
Path({dest_tar!r}).unlink()
print(json.dumps({{'id': {IDENTITY!r}, 'documentId': {doc_id!r}, 'sha256': {digest!r}, 'blocks': {len(blocks)}}}))
"""))
        print("Cloud deploy receipt:", json.dumps(receipt), flush=True)

    # Category: metadata only, the same UPDATE as the Library's /api/preferences route.
    remote_py(client, pre + f"""
with server.database() as db:
    db.execute('UPDATE readers SET category=? WHERE id=?', ({CATEGORY!r}, {IDENTITY!r}))
""")

    online = json.loads(remote_py(client, pre + f"""
rid = {IDENTITY!r}
row = server.get_reader(rid)
if row['port'] is None:
    with server.database() as db:
        used = {{x[0] for x in db.execute('SELECT port FROM readers WHERE port IS NOT NULL')}}
        for port in range(8900, 9899):
            if port in used:
                continue
            try:
                with socket.socket() as sock:
                    sock.bind(('127.0.0.1', port))
                break
            except OSError:
                continue
        else:
            raise ValueError('No free library port')
        db.execute('UPDATE readers SET port=? WHERE id=? AND port IS NULL', (port, rid))
print(json.dumps(server.open_reader(rid)))
"""))
    print("Cloud open_reader:", json.dumps(online), flush=True)

    readback = json.loads(remote_py(client, pre + f"""
import urllib.request, time
files = {json.dumps(sorted(checked))!r}
files = json.loads(files)
disk = {{f: hashlib.sha256((target / f).read_bytes()).hexdigest() for f in files}}
doc = hashlib.sha256((target / 'notion-reader/data/document.json').read_bytes()).hexdigest()
row = server.get_reader({IDENTITY!r})
with server.database() as db:
    total = db.execute('SELECT COUNT(*) FROM readers').fetchone()[0]
    full = dict(db.execute('SELECT id, doc_id, root, title, category, port FROM readers WHERE id=?', ({IDENTITY!r},)).fetchone())
served = {{}}
base = 'http://127.0.0.1:%d' % row['port']
for attempt in range(30):
    try:
        urllib.request.urlopen(base + '/app/index.html', timeout=5).read(); break
    except Exception:
        time.sleep(1)
state = json.loads(urllib.request.urlopen(base + '/api/document', timeout=20).read())
served['document'] = hashlib.sha256(json.dumps(state.get('document', state), ensure_ascii=False, sort_keys=True).encode()).hexdigest()
served['blocks'] = len(state.get('document', state)['blocks'])
for f in [x for x in files if x.startswith('notion-reader/figures/')]:
    served[f] = hashlib.sha256(urllib.request.urlopen(base + '/' + f.split('notion-reader/', 1)[1], timeout=20).read()).hexdigest()
print(json.dumps({{'disk': disk, 'document': doc, 'row': full, 'total': total, 'served': served}}))
"""))

local_canonical = hashlib.sha256(json.dumps(saved_state["document"], ensure_ascii=False, sort_keys=True).encode()).hexdigest()
assert readback["document"] == digest, "remote document SHA-256 differs"
assert readback["disk"] == checked, "remote asset hashes differ"
assert readback["served"]["blocks"] == len(blocks)
figure_mismatch = [f for f in checked if f.startswith("notion-reader/figures/") and readback["served"].get(f) != checked[f]]
assert not figure_mismatch, f"served figures differ: {figure_mismatch}"
guard = subprocess.run(["curl", "-s", "-o", "/dev/null", "-w", "%{http_code}", "--max-time", "20", f"{GATEWAY}/readers/{IDENTITY}/app/index.html"],
                       capture_output=True, text=True).stdout.strip()
record = {
    "verifiedAt": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "catalogId": IDENTITY, "documentId": doc_id, "title": title,
    "category": readback["row"]["category"], "remoteRow": readback["row"], "catalogTotalReaders": readback["total"],
    "localLibraryUrl": "http://127.0.0.1:8840/",
    "cloudLibraryUrl": GATEWAY + "/", "cloudReaderUrl": f"{GATEWAY}/readers/{IDENTITY}/app/index.html",
    "authGuardStatusWithoutCredentials": guard, "authGuard401Verified": guard == "401",
    "documentSha256": digest, "documentCanonicalSha256": local_canonical,
    "servedDocumentCanonicalSha256": readback["served"]["document"], "servedDocumentCanonicalMatches": readback["served"]["document"] == local_canonical,
    "blocksVerified": readback["served"]["blocks"], "narrationPlansVerified": plans,
    "assetsVerified": [{"file": f, "sha256": h} for f, h in checked.items()],
}
(PROJECT / "qa/hosted-sync.json").write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")
print("Hosted sync verified:", json.dumps({k: record[k] for k in ("catalogId", "category", "blocksVerified", "authGuard401Verified", "servedDocumentCanonicalMatches")}), flush=True)
