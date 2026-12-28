#!/usr/bin/env python3
"""List the files inside NCBI's raw-signal archives without downloading them.

A tar stores a 512-byte header before each file, so we read a header, skip the file
with an HTTP range request, and read the next header.

usage: list_remote_tars.py SAMPLE [SAMPLE ...] > resources/ont_archive_contents.tsv
"""
import re
import sys
import tarfile
import time
import urllib.request


class RangeFile:
    """Read-only, seekable view of a URL."""

    def __init__(self, url, block=65536):
        self.url, self.block, self.pos, self.start, self.buf, self.fetched = url, block, 0, 0, b"", 0
        with self._get(0, 0) as r:
            if r.status != 206:
                raise OSError(f"server ignored the range request (HTTP {r.status})")
            self.size = int(r.headers["Content-Range"].rsplit("/", 1)[1])

    def _get(self, a, b):
        for attempt in range(5):
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={a}-{b}"})
                return urllib.request.urlopen(req, timeout=60)
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(2 ** attempt)

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset + (0, self.pos, self.size)[whence]
        return self.pos

    def read(self, n=-1):
        n = self.size - self.pos if n < 0 else min(n, self.size - self.pos)
        if n <= 0:
            return b""
        if not (self.start <= self.pos and self.pos + n <= self.start + len(self.buf)):
            end = min(self.pos + max(n, self.block), self.size) - 1
            with self._get(self.pos, end) as r:
                self.buf, self.start = r.read(), self.pos
            self.fetched += len(self.buf)
        i = self.pos - self.start
        out = self.buf[i:i + n]
        self.pos += len(out)
        return out


def main(samples):
    print("sample", "run", "bytes", "data_offset", "path", "url", sep="\t")
    for line in open("resources/ont_overlap.tsv"):
        f = line.rstrip("\n").split("\t")
        if not f[3].endswith("_slow5") or not any(s in f[1] for s in samples):
            continue
        links = re.findall(r'"link":\s*"(https://[^"]+)"', open(f"resources/sdl_{f[0]}.json").read())
        if not links:
            print(f"{f[0]}: no https link found", file=sys.stderr)
            continue
        remote, n = RangeFile(links[0]), 0
        with tarfile.open(fileobj=remote, mode="r:") as tar:
            for m in tar:
                if m.isfile():
                    n += 1
                    print(f[1].split("_")[0], f[0], m.size, m.offset_data, m.name, links[0], sep="\t", flush=True)
        print(f"{f[1]} {f[0]}: {n} files in {remote.size / 1e9:.0f} GB, "
              f"read {remote.fetched / 1e6:.1f} MB to list them", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
