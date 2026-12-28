#!/usr/bin/env python3
"""Stream a Nanopore run's raw signal from NCBI and keep only the reads we need.

The archives hold BLOW5 files of 10-100 GB without an index, so every record has to pass
by once. Each record starts with its size, and the read ID is its first field, so only the
first bytes are decompressed. Matching records are copied unchanged into a small BLOW5.
Stops as soon as every wanted read is found. A dropped connection resumes where it was.

usage: ont_signal.py RUN LOCUS [--contents FILE]     -> results/ont/signal/RUN.LOCUS.*.blow5
"""
import csv
import os
import struct
import sys
import time
import urllib.request
import zlib

MAGIC, EOF = b"BLOW5\1", b"5WOLB"


class Stream:
    """Sequential reader of bytes [start, end) of a URL that reconnects after errors."""

    def __init__(self, url, start, end):
        self.url, self.pos, self.end, self.r, self.fails = url, start, end, None, 0

    def _chunk(self, n):
        while True:
            try:
                if self.r is None:
                    req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.end - 1}"})
                    self.r = urllib.request.urlopen(req, timeout=120)
                    if self.r.status != 206:
                        sys.exit(f"server ignored the range request (HTTP {self.r.status})")
                b = self.r.read(n)
                if not b:
                    raise OSError("connection closed early")
                self.pos += len(b)
                self.fails = 0
                return b
            except Exception as e:
                self.r, self.fails = None, self.fails + 1
                if self.fails > 20:
                    raise
                print(f"  reconnecting at byte {self.pos}: {e}", file=sys.stderr, flush=True)
                time.sleep(min(60, 2 ** self.fails))

    def chunks(self, size=1 << 22):
        while self.pos < self.end:
            yield self._chunk(min(size, self.end - self.pos))


def read_id(record, compression):
    if compression == 1:
        head = zlib.decompressobj().decompress(record[:512], 128)
    elif compression == 2:
        import zstandard
        head = zstandard.ZstdDecompressor().decompressobj().decompress(record)
    else:
        head = record[:128]
    n = struct.unpack_from("<H", head)[0]
    return head[2:2 + n].decode()


def extract(stream, wanted, out_path):
    """Copy the wanted records; return the IDs found and the number of records seen."""
    it, buf, off = stream.chunks(), b"", 0

    def need(n):
        nonlocal buf, off
        if len(buf) - off < n:
            parts, have = [buf[off:]], len(buf) - off
            while have < n:
                b = next(it, None)
                if b is None:
                    raise EOFError("file ended in the middle of a record")
                parts.append(b)
                have += len(b)
            buf, off = b"".join(parts), 0

    need(68)
    if buf[:6] != MAGIC:
        sys.exit("not a BLOW5 file: the archive offsets are wrong")
    compression = buf[9]
    size = 68 + struct.unpack_from("<I", buf, 64)[0]
    need(size)
    found, seen, t0, last = set(), 0, time.time(), time.time()
    with open(out_path + ".partial", "wb") as out:
        out.write(buf[:size])
        off = size
        while len(found) < len(wanted):
            need(5)
            if buf[off:off + 5] == EOF:
                break
            need(8)
            n = struct.unpack_from("<Q", buf, off)[0]
            need(8 + n)
            seen += 1
            rid = read_id(buf[off + 8:off + 8 + (min(n, 512) if compression == 1 else n)], compression)
            if rid in wanted:
                out.write(buf[off:off + 8 + n])
                found.add(rid)
            off += 8 + n
            if time.time() - last > 300:
                last = time.time()
                print(f"  {seen:,} reads passed, {len(found)}/{len(wanted)} found, "
                      f"{(last - t0) / 60:.0f} min", file=sys.stderr, flush=True)
        out.write(EOF)
    if found:
        os.replace(out_path + ".partial", out_path)
    else:
        os.remove(out_path + ".partial")
    return found, seen


def main(run, locus, contents="resources/ont_archive_contents.tsv"):
    wanted = set(open(f"results/ont/{run}.{locus}.read_ids.txt").read().split())
    os.makedirs("results/ont/signal", exist_ok=True)
    total = len(wanted)
    with open(contents) as f:
        files = [r for r in csv.DictReader(f, delimiter="\t") if r["run"] == run and r["path"].endswith(".blow5")]
    if not files:
        sys.exit(f"no BLOW5 files listed for {run}")
    for r in sorted(files, key=lambda r: int(r["bytes"])):
        if not wanted:
            break
        name = os.path.basename(r["path"])[:-6]
        a, n = int(r["data_offset"]), int(r["bytes"])
        print(f"{name}: {n / 1e9:.1f} GB, looking for {len(wanted)} reads", flush=True)
        found, seen = extract(Stream(r["url"], a, a + n), wanted, f"results/ont/signal/{run}.{locus}.{name}.blow5")
        wanted -= found
        print(f"  found {len(found)} after {seen:,} reads", flush=True)
    print(f"{run} {locus}: signal for {total - len(wanted)} of {total} reads")


if __name__ == "__main__":
    a, c = sys.argv[1:], {}
    if "--contents" in a:
        i = a.index("--contents")
        c["contents"] = a[i + 1]
        del a[i:i + 2]
    if len(a) != 2:
        sys.exit(__doc__)
    main(*a, **c)
