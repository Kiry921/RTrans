"""Hashing helpers shared by manifest, lockfile and plan modules."""

from __future__ import annotations

import hashlib
from pathlib import Path


def hash_bytes(data: bytes, algorithm: str = "sha256") -> str:
    return hashlib.new(algorithm, data).hexdigest()


def hash_file(path: Path | str, algorithm: str = "sha256") -> str:
    h = hashlib.new(algorithm)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hash_bytes(data, "sha256")


def sha256_file(path: Path | str) -> str:
    return hash_file(path, "sha256")


def normalized_sha256(data: str | bytes) -> str:
    """SHA-256 with CRLF/CR normalized to LF (cross-platform snapshots)."""
    if isinstance(data, str):
        data = data.encode("utf-8")
    data = bytes(data).replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(data).hexdigest()


def normalized_file_sha256(path: Path | str) -> str:
    """Streaming SHA-256 of a text file with CRLF/CR normalized to LF."""
    h = hashlib.sha256()
    pending_cr = False
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            if pending_cr:
                chunk = b"\r" + chunk
                pending_cr = False
            if chunk.endswith(b"\r"):
                chunk = chunk[:-1]
                pending_cr = True
            chunk = chunk.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
            h.update(chunk)
    if pending_cr:
        h.update(b"\n")
    return h.hexdigest()
