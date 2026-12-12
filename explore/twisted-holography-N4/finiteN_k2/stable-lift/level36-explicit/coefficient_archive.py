"""Lossless numbered archives of complete rational-coefficient records."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHUNK_RECORDS = 250000


def records(path, field="records"):
    """Read one complete JSON record at a time, retaining its exact encoding."""
    decoder = json.JSONDecoder()
    marker = '"' + field + '":['
    with gzip.open(path, "rt") as stream:
        buffer = ""
        while marker not in buffer:
            block = stream.read(65536)
            if not block:
                raise ValueError("coefficient array is absent")
            buffer += block
        position = buffer.index(marker) + len(marker)
        while True:
            while position >= len(buffer) or buffer[position] in " \n\t\r,":
                if position < len(buffer):
                    position += 1
                else:
                    buffer = stream.read(65536)
                    position = 0
                    if not buffer:
                        raise ValueError("coefficient array is truncated")
            if buffer[position] == "]":
                suffix = buffer[position + 1:] + stream.read()
                assert suffix.strip() == "}"
                return
            while True:
                try:
                    value, end = decoder.raw_decode(buffer, position)
                    break
                except json.JSONDecodeError:
                    block = stream.read(65536)
                    if not block:
                        raise ValueError("coefficient record is truncated")
                    buffer = buffer[position:] + block
                    position = 0
            yield value, buffer[position:end]
            position = end
            if position > 65536:
                buffer = buffer[position:]
                position = 0


def verify(path):
    document = json.loads(path.read_text())
    complete_hash = hashlib.sha256()
    total, previous = 0, None
    for row in document["chunks"]:
        chunk = path.parent / row["file"]
        assert hashlib.sha256(chunk.read_bytes()).hexdigest() == row["sha256"]
        assert chunk.stat().st_size == row["bytes"] < 4 * 1024 * 1024
        local_hash, count = hashlib.sha256(), 0
        for value, encoded in records(chunk):
            key = tuple(map(tuple, value[0]))
            assert previous is None or previous < key
            previous = key
            assert len(value) == 2 and isinstance(value[1], str)
            record = (encoded + "\n").encode()
            complete_hash.update(record)
            local_hash.update(record)
            count += 1
        assert count == row["records"]
        assert local_hash.hexdigest() == row["ordered_record_sha256"]
        assert row["first_record"] == total
        total += count
    assert total == document["complete_records"]
    assert complete_hash.hexdigest() == document["ordered_record_sha256"]
    return document


def split(path, manifest):
    rows, complete_hash, total = [], hashlib.sha256(), 0
    stream, count, local_hash, chunk = None, 0, None, None

    def finish():
        stream.write(b"]}")
        stream.close()
        payload = chunk.read_bytes()
        assert len(payload) < 4 * 1024 * 1024
        rows.append({"file": chunk.name, "first_record": total - count,
                     "records": count, "bytes": len(payload),
                     "sha256": hashlib.sha256(payload).hexdigest(),
                     "ordered_record_sha256": local_hash.hexdigest()})

    for value, encoded in records(path, "coefficients"):
        if stream is None or count == CHUNK_RECORDS:
            if stream is not None:
                finish()
            chunk = manifest.parent / f"next-classical-{len(rows):03d}.json.gz"
            stream = gzip.GzipFile(filename=str(chunk), mode="wb", compresslevel=6, mtime=0)
            stream.write(b'{"records":[')
            count, local_hash = 0, hashlib.sha256()
        if count:
            stream.write(b",")
        stream.write(encoded.encode())
        record = (encoded + "\n").encode()
        local_hash.update(record)
        complete_hash.update(record)
        count += 1
        total += 1
    if stream is not None:
        finish()
    result = {"format": "ordered complete rational coefficient records",
              "basis": "exact centred physical letters with original auxiliary words",
              "meaning": "complete Q(C1); C1 is minus first-endpoint-polarized.json.gz",
              "complete_records": total,
              "ordered_record_sha256": complete_hash.hexdigest(),
              "chunks": rows}
    manifest.write_text(json.dumps(result, indent=2) + "\n")
    assert verify(manifest) == result
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split", action="store_true")
    args = parser.parse_args()
    manifest = HERE / "next-classical-manifest.json"
    if args.split:
        result = split(HERE / "next-classical-centred.json.gz", manifest)
    else:
        result = verify(manifest)
    print(json.dumps({"complete_records": result["complete_records"],
                      "chunks": len(result["chunks"]),
                      "ordered_record_sha256": result["ordered_record_sha256"]}, indent=2))
