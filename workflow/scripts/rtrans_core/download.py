"""Chunked, resumable HTTP downloads with explicit provenance.

Designed for flaky networks: files are downloaded in small Range requests
(default 64 KiB) when the server supports ``Accept-Ranges: bytes``, with
per-chunk retries and a resumable ``.part`` file.  Servers without Range
support fall back to a streamed chunked GET.  The final file is moved into
place atomically and its SHA-256/size are returned.
"""
from __future__ import annotations

import concurrent.futures
import hashlib
import os
import time
import urllib.error
import urllib.request
from pathlib import Path

DEFAULT_CHUNK_SIZE = 65536
DEFAULT_RETRIES = 5
DEFAULT_TIMEOUT = 120
DEFAULT_USER_AGENT = "RTrans-functional-db/1.0 (+chunked downloader)"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _request(url: str, *, method="GET", headers=None, timeout=DEFAULT_TIMEOUT):
    hdrs = {"User-Agent": DEFAULT_USER_AGENT}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs, method=method)
    return urllib.request.urlopen(req, timeout=timeout)


def _probe(url: str, timeout=DEFAULT_TIMEOUT):
    """Return (content_length, accept_ranges, etag, last_modified)."""
    try:
        with _request(url, method="HEAD", timeout=timeout) as resp:
            headers = resp.headers
            length = headers.get("Content-Length")
            return (
                int(length) if length and length.isdigit() else None,
                "bytes" in (headers.get("Accept-Ranges") or "").lower(),
                headers.get("ETag"),
                headers.get("Last-Modified"),
            )
    except Exception:
        return None, False, None, None


def _download_range(url, part_path, start, end, timeout):
    req_headers = {"Range": f"bytes={start}-{end}"}
    with _request(url, headers=req_headers, timeout=timeout) as resp:
        status = getattr(resp, "status", 200)
        data = resp.read()
        if status == 206:
            return data, 206
        # Server ignored Range and returned the full body.
        return data, status


def _download_parallel_range(url, dest, length, chunk_size, workers, retries,
                             timeout, sleep_seconds):
    """Fetch all byte ranges in parallel and assemble in order."""
    ranges = []
    offset = 0
    idx = 0
    while offset < length:
        end = min(offset + chunk_size - 1, length - 1)
        ranges.append((idx, offset, end))
        offset = end + 1
        idx += 1

    def fetch(item):
        i, start, end = item
        last_err = None
        for attempt in range(max(1, int(retries))):
            try:
                data, status = _download_range(url, None, start, end, timeout)
                if status == 206 and len(data) == (end - start + 1):
                    return i, data
                if status == 200 and len(data) == length:
                    # Server returned the whole file; slice our range.
                    return i, data[start:end + 1]
                raise RuntimeError(f"unexpected status/size {status}/{len(data)}")
            except Exception as exc:
                last_err = exc
                time.sleep(min(30.0, sleep_seconds * (attempt + 1)))
        raise RuntimeError(f"range {start}-{end} failed: {last_err}")

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, int(workers))) as ex:
        for i, data in ex.map(fetch, ranges):
            results[i] = data
    part = dest.with_name(dest.name + ".part")
    with open(part, "wb") as fh:
        for i in range(len(ranges)):
            fh.write(results[i])
    return part


def download_file_chunked(
    url,
    dest,
    *,
    chunk_size=DEFAULT_CHUNK_SIZE,
    retries=DEFAULT_RETRIES,
    timeout=DEFAULT_TIMEOUT,
    expected_sha256=None,
    refresh=False,
    sleep_seconds=2.0,
    workers=1,
):
    """Download ``url`` to ``dest`` in chunks and return provenance metadata."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if chunk_size < 1024:
        raise ValueError("chunk_size must be >= 1024 bytes")
    if dest.is_file() and not refresh:
        sha = _sha256_file(dest)
        if expected_sha256 and sha.lower() != str(expected_sha256).lower():
            raise ValueError(f"existing file SHA-256 mismatch for {dest}: {sha}")
        return {
            "url": url,
            "path": str(dest),
            "size": dest.stat().st_size,
            "sha256": sha,
            "chunk_size": int(chunk_size),
            "chunks": 0,
            "mode": "cached",
            "etag": None,
            "last_modified": None,
        }
    length, accept_ranges, etag, last_modified = _probe(url, timeout=timeout)
    part = dest.with_name(dest.name + ".part")
    if refresh and part.exists():
        part.unlink()
    last_error = None
    if accept_ranges and length and int(workers) > 1:
        if refresh and part.exists():
            part.unlink()
        part = _download_parallel_range(
            url, dest, int(length), int(chunk_size), int(workers),
            int(retries), timeout, sleep_seconds,
        )
        accept_ranges = True
    elif accept_ranges and length:
        offset = part.stat().st_size if part.exists() else 0
        if offset > length:
            part.unlink()
            offset = 0
        with open(part, "ab") as fh:
            while offset < length:
                end = min(offset + int(chunk_size) - 1, length - 1)
                ok = False
                for attempt in range(int(retries)):
                    try:
                        data, status = _download_range(url, part, offset, end, timeout)
                        if status == 206:
                            if not data:
                                raise RuntimeError("empty chunk")
                            fh.write(data)
                            fh.flush()
                            offset += len(data)
                            ok = True
                            break
                        # Range unsupported despite header; restart with stream mode.
                        fh.close()
                        part.unlink(missing_ok=True)
                        accept_ranges = False
                        break
                    except Exception as exc:
                        last_error = exc
                        time.sleep(min(30.0, sleep_seconds * (attempt + 1)))
                if not ok:
                    if accept_ranges:
                        raise RuntimeError(
                            f"chunk download failed at offset {offset}/{length}: {last_error}"
                        )
                    break
        if accept_ranges and part.exists() and part.stat().st_size != length:
            raise RuntimeError(
                f"incomplete chunked download: {part.stat().st_size} != {length}"
            )
        if not accept_ranges and part.exists():
            part.unlink()
    if not accept_ranges or not length:
        # Streaming fallback with per-read chunking and retries.
        for attempt in range(int(retries)):
            try:
                with _request(url, timeout=timeout) as resp, open(part, "wb") as fh:
                    while True:
                        buf = resp.read(int(chunk_size))
                        if not buf:
                            break
                        fh.write(buf)
                break
            except Exception as exc:
                last_error = exc
                if part.exists():
                    part.unlink()
                if attempt + 1 >= int(retries):
                    raise RuntimeError(f"stream download failed: {last_error}")
                time.sleep(min(30.0, sleep_seconds * (attempt + 1)))
    if not part.is_file():
        raise RuntimeError(f"download produced no file: {url}")
    sha = _sha256_file(part)
    if expected_sha256 and sha.lower() != str(expected_sha256).lower():
        raise ValueError(f"SHA-256 mismatch for {url}: {sha}")
    os.replace(part, dest)
    return {
        "url": url,
        "path": str(dest),
        "size": dest.stat().st_size,
        "sha256": sha,
        "chunk_size": int(chunk_size),
        "chunks": (int((dest.stat().st_size + chunk_size - 1) // chunk_size)
                   if accept_ranges and length else None),
        "mode": "range" if (accept_ranges and length) else "stream",
        "etag": etag,
        "last_modified": last_modified,
    }
