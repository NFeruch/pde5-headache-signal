import hashlib
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer
import os
import subprocess
import tempfile
import unittest
from pathlib import Path


class FetchTest(unittest.TestCase):
    def test_cc_rejects_bad_metadata_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "data").mkdir()
            (root / "data/cc.tar").write_bytes(b"fixture")
            digest = hashlib.sha256(b"fixture").hexdigest()
            (root / "sums").write_text(f"{digest}  data/cc.tar\n")
            target = root / "data/metadata.rar"
            target.write_bytes(b"invalid")
            result = subprocess.run(["bash", Path("fetch.sh").resolve(), "cc"],
                                    cwd=root, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"data/metadata.rar: FAILED", result.stdout)
            self.assertEqual(target.read_bytes(), b"invalid")

    def test_failed_downloads_and_existing_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            curl = root / "curl"
            curl.write_text('#!/bin/sh\nprintf partial > "$5"\nexit "$CODE"\n')
            curl.chmod(0o700)
            target = root / "data/Final_CD45_neg_Dura.rds"
            for code in ("18", "0", "0"):
                result = subprocess.run(
                    ["bash", Path("fetch.sh").resolve(), "full"], cwd=root,
                    env=dict(os.environ, PATH=tmp + ":" + os.environ["PATH"], CODE=code),
                    capture_output=True,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(list(target.parent.glob(".download.*")))
                self.assertEqual(Path(str(target) + ".part").read_bytes(), b"partial")
                if target.exists():
                    self.assertEqual(target.read_bytes(), b"existing")
                elif code == "0":
                    self.assertIn(b"FAILED", result.stdout)
                    target.write_bytes(b"existing")

    def test_resume_after_disconnect(self):
        payload = b"complete object"
        ranges = []

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                ranges.append(self.headers.get("Range"))
                if len(ranges) == 1:
                    self.send_response(200)
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:5])
                else:
                    self.send_response(206)
                    self.send_header("Content-Range", "bytes 5-14/15")
                    self.end_headers()
                    self.wfile.write(payload[5:])

        with tempfile.TemporaryDirectory() as tmp:
            server = self.enterContext(HTTPServer(("127.0.0.1", 0), Handler))
            thread = threading.Thread(target=server.serve_forever)
            thread.start()
            self.addCleanup(thread.join)
            self.addCleanup(server.shutdown)
            root = Path(tmp)
            script = Path("fetch.sh").read_text()
            script = script.replace("https://zenodo.org", f"http://127.0.0.1:{server.server_port}")
            script = script.replace("63fc74ba2d15ab1ac9cd9b6ada022833", hashlib.md5(payload).hexdigest())
            (root / "fetch.sh").write_text(script)
            target = root / "data/Final_CD45_neg_Dura.rds"
            part = Path(str(target) + ".part")

            def fetch():
                return subprocess.run(["bash", "fetch.sh", "full"], cwd=root,
                                      env=dict(os.environ, NO_PROXY="127.0.0.1"), capture_output=True)

            self.assertNotEqual(fetch().returncode, 0)
            self.assertFalse(target.exists())
            self.assertEqual(part.read_bytes(), payload[:5])
            result = fetch()
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(ranges, [None, "bytes=5-"])
            self.assertEqual(target.read_bytes(), payload)
            self.assertFalse(part.exists())
