import os
import subprocess
import tempfile
import unittest
from pathlib import Path


class FetchTest(unittest.TestCase):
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
                if target.exists():
                    self.assertEqual(target.read_bytes(), b"existing")
                elif code == "0":
                    self.assertIn(b"FAILED", result.stdout)
                    target.write_bytes(b"existing")
