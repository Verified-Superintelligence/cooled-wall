"""Verify the supplied certificate with the Python standard library."""
from hashlib import sha256
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

DIGESTS = {
    "thermal.py": "eacf82ea86bb212886788141bde76354df501392de54f59f2c07303bfcacb877",
    "endpoints.py": "4e3cc0be86291a4c08addf6afcefdf9d8767b0cf7fd03c5818e308643f625546",
    "audit.py": "723bf7cd6cdad6d86282d443233addee593190eb6792851071fa38fc2efcaf8d",
    "negative_tests.py": "ce0654f744f314956f31be5755ffc83428d12dec7ca00529eae57a30b23e272a",
    "witness.json": "0f9c5957ce3e67b0209ff778944035d4f6f53a60f2c0aa18bd1731ebc83633e1",
}
STEPS = [("thermal.py",), ("endpoints.py",), ("audit.py", "."), ("negative_tests.py",)]


def main():
    if sys.version_info < (3, 9):
        raise SystemExit("Python 3.9 or later is required.")
    root = Path(__file__).resolve().parent
    with TemporaryDirectory() as directory:
        # Only the verified source bytes and data enter the import directory.
        for name, digest in DIGESTS.items():
            data = (root / name).read_bytes()
            if sha256(data).hexdigest() != digest:
                raise SystemExit("SHA-256 mismatch for " + name)
            (Path(directory) / name).write_bytes(data)
        print("Verified all five SHA-256 digests.", flush=True)
        for step in STEPS:
            print("\nRunning", *step, flush=True)
            run([sys.executable, "-E", "-S", "-B", *step], cwd=directory, check=True)
    print("\nPASS: all certificate checks and negative controls completed.")


if __name__ == "__main__":
    main()
