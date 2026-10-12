#!/usr/bin/env python3
"""Read-only probe of the public Zenodo HDF5 through HTTP byte ranges."""
import argparse
import collections
import concurrent.futures
import http.client
import io
import socket
import ssl
import time
import urllib.parse

import h5py


class FixedHTTPSConnection(http.client.HTTPSConnection):
    def __init__(self, host, ip, **kwargs):
        self._fixed_ip = ip
        super().__init__(host, **kwargs)

    def connect(self):
        sock = socket.create_connection((self._fixed_ip, self.port), self.timeout)
        self.sock = self._context.wrap_socket(sock, server_hostname=self.host)


class HTTPRangeReader(io.RawIOBase):
    def __init__(self, url, size, ip, block_size=262144, cache_blocks=16):
        self.url = urllib.parse.urlsplit(url)
        self.size = int(size)
        defaults = ["137.138.153.219", "188.185.43.153", "137.138.52.235",
                    "188.185.48.75", "188.184.98.114", "188.184.103.118"]
        self.ips = [ip] + [x for x in defaults if x != ip]
        self.block_size = int(block_size)
        self.cache_blocks = int(cache_blocks)
        self.pos = 0
        self.cache = collections.OrderedDict()
        self.bytes_downloaded = 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET: new = offset
        elif whence == io.SEEK_CUR: new = self.pos + offset
        elif whence == io.SEEK_END: new = self.size + offset
        else: raise ValueError(f"Unsupported whence {whence}")
        if new < 0: raise ValueError("Negative seek")
        self.pos = min(int(new), self.size)
        return self.pos

    def _fetch(self, start, end, ip_offset=0):
        path = self.url.path + (("?" + self.url.query) if self.url.query else "")
        expected = end - start + 1
        last_error = None
        for attempt in range(30):
            conn = None
            try:
                ip = self.ips[(ip_offset + attempt) % len(self.ips)]
                conn = FixedHTTPSConnection(self.url.hostname, ip,
                                            context=ssl.create_default_context(), timeout=180)
                conn.request("GET", path, headers={"Range": f"bytes={start}-{end}",
                                                   "User-Agent": "Project1-JASB-range-reader/1.0"})
                response = conn.getresponse()
                data = response.read()
                if response.status != 206:
                    raise OSError(f"HTTP {response.status} {response.reason}")
                if len(data) != expected:
                    raise OSError(f"Short range read {len(data)} != {expected}")
                self.bytes_downloaded += len(data)
                return data
            except Exception as exc:
                last_error = exc
                time.sleep(min(30, 2 + attempt))
            finally:
                if conn is not None:
                    try: conn.close()
                    except Exception: pass
        raise OSError(f"Range request failed after retries: {start}-{end}: {last_error}")

    def _block(self, block_id):
        if block_id in self.cache:
            self.cache.move_to_end(block_id)
            return self.cache[block_id]
        start = block_id * self.block_size
        end = min(self.size - 1, start + self.block_size - 1)
        data = self._fetch(start, end)
        self.cache[block_id] = data
        self.cache.move_to_end(block_id)
        while len(self.cache) > self.cache_blocks:
            self.cache.popitem(last=False)
        return data

    def readinto(self, target):
        if self.pos >= self.size: return 0
        needed = min(len(target), self.size - self.pos)
        if needed >= self.block_size * 2:
            # Zenodo/CERN throttles individual connections.  Fetch independent
            # byte ranges concurrently across the official backend IPs while
            # preserving their exact order in the file-like stream.
            view = memoryview(target); request_size = 1024 * 1024
            ranges = []
            done = 0
            while done < needed:
                take = min(request_size, needed - done)
                ranges.append((done, self.pos + done, self.pos + done + take - 1))
                done += take
            def one(item):
                offset, start, end = item
                data = self._fetch(start, end, offset // request_size)
                return offset, data
            with concurrent.futures.ThreadPoolExecutor(max_workers=min(6, len(ranges))) as pool:
                for offset, data in pool.map(one, ranges):
                    view[offset:offset + len(data)] = data
            self.pos += needed
            return needed
        view = memoryview(target)
        done = 0
        while done < needed:
            block_id = self.pos // self.block_size
            block = self._block(block_id)
            offset = self.pos % self.block_size
            take = min(needed - done, len(block) - offset)
            view[done:done + take] = block[offset:offset + take]
            done += take; self.pos += take
        return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--size", type=int, required=True)
    ap.add_argument("--ip", default="137.138.153.219")
    args = ap.parse_args()
    reader = HTTPRangeReader(args.url, args.size, args.ip)
    with h5py.File(reader, "r") as h5:
        print("keys", list(h5.keys()))
        for key in h5.keys():
            obj = h5[key]
            if isinstance(obj, h5py.Dataset):
                print(key, "shape=", obj.shape, "dtype=", obj.dtype,
                      "chunks=", obj.chunks, "compression=", obj.compression)
    print("range_bytes_downloaded", reader.bytes_downloaded)


if __name__ == "__main__":
    main()
