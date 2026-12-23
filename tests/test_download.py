import hashlib
import http.server
import socketserver
import tempfile
import threading
import unittest
from pathlib import Path

import sys
from helpers import ROOT
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
from rtrans_core.download import download_file_chunked  # noqa: E402


class _RangeHandler(http.server.BaseHTTPRequestHandler):
    payload = b"0123456789abcdef" * 100

    def log_message(self, *args):
        return

    def do_HEAD(self):
        self.send_response(200)
        self.send_header("Content-Length", str(len(self.payload)))
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("ETag", '"test-etag"')
        self.end_headers()

    def do_GET(self):
        rng = self.headers.get("Range")
        if rng and rng.startswith("bytes="):
            start_s, end_s = rng.split("=", 1)[1].split("-", 1)
            start = int(start_s)
            end = int(end_s) if end_s else len(self.payload) - 1
            chunk = self.payload[start:end + 1]
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{end}/{len(self.payload)}")
            self.send_header("Content-Length", str(len(chunk)))
            self.end_headers()
            self.wfile.write(chunk)
        else:
            self.send_response(200)
            self.send_header("Content-Length", str(len(self.payload)))
            self.end_headers()
            self.wfile.write(self.payload)


class DownloadTests(unittest.TestCase):
    def test_chunked_range_download_and_checksum(self):
        srv = socketserver.TCPServer(("127.0.0.1", 0), _RangeHandler)
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            with tempfile.TemporaryDirectory() as td:
                dest = Path(td) / "nested" / "file.bin"
                meta = download_file_chunked(
                    f"http://127.0.0.1:{port}/file.bin", dest,
                    chunk_size=1024, retries=2,
                )
                self.assertEqual(dest.read_bytes(), _RangeHandler.payload)
                self.assertEqual(meta["mode"], "range")
                self.assertEqual(meta["size"], len(_RangeHandler.payload))
                self.assertEqual(meta["sha256"], hashlib.sha256(_RangeHandler.payload).hexdigest())
                self.assertGreater(meta["chunks"], 1)
                # cached second call does not redownload
                meta2 = download_file_chunked(f"http://127.0.0.1:{port}/file.bin", dest)
                self.assertEqual(meta2["mode"], "cached")
                # parallel Range workers
                dest3 = Path(td) / "parallel.bin"
                meta3 = download_file_chunked(
                    f"http://127.0.0.1:{port}/file.bin", dest3,
                    chunk_size=1024, workers=4, retries=2,
                )
                self.assertEqual(dest3.read_bytes(), _RangeHandler.payload)
                self.assertEqual(meta3["sha256"], hashlib.sha256(_RangeHandler.payload).hexdigest())
        finally:
            srv.shutdown()
            srv.server_close()

    def test_fetch_functional_db_manifest_contract_with_mocked_download(self):
        from unittest import mock
        import fetch_functional_db as ffd

        def fake_download(url, dest, **kwargs):
            dest = Path(dest)
            dest.parent.mkdir(parents=True, exist_ok=True)
            data = b"test-payload-" + url.encode("utf-8")
            dest.write_bytes(data)
            return {
                "url": url, "path": str(dest), "size": len(data),
                "sha256": hashlib.sha256(data).hexdigest(),
                "chunk_size": 1024, "chunks": 1, "mode": "range",
                "etag": None, "last_modified": None,
            }

        with tempfile.TemporaryDirectory() as td, mock.patch.object(
            ffd, "download_file_chunked", side_effect=fake_download
        ):
            root = Path(td)
            manifest, out = ffd.fetch_functional_db(
                root, only=["planttfdb"], chunk_size=1024,
            )
            self.assertTrue((out / "functional_resources.manifest.json").is_file())
            self.assertIn("resources", manifest)
            self.assertIn("chunk_size", manifest)
            self.assertEqual(manifest["status"], "ok")
            self.assertTrue(manifest["files"])
            manifest2, out2 = ffd.fetch_functional_db(
                root, only=["plantregmap"], chunk_size=1024,
            )
            self.assertEqual(manifest2["status"], "ok")
            self.assertEqual(len(manifest2["resources"]), 4)
            self.assertTrue(any(r["id"] == "plantregmap_merged_ath" for r in manifest2["resources"]))


if __name__ == "__main__":
    unittest.main()
