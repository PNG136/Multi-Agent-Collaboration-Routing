import os
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import bundle

text = bundle.build_bundled_text(version="v07", minify=True).replace("\r\n", "\n")
out_cpp = os.path.join(ROOT, "scripts", "analysis", "v07_bundled_test.cpp")
out_exe = os.path.join(ROOT, "scripts", "analysis", "v07_bundled_test.exe")
with open(out_cpp, "wb") as f:
    f.write(text.encode("utf-8"))

print(f"Wrote {out_cpp}: {len(text.encode('utf-8'))} / 65535 bytes ({100*len(text.encode('utf-8'))/65535:.2f}%)")
print("--- First 25 lines of bundled file ---")
for i, ln in enumerate(text.splitlines()[:25], 1):
    print(f"{i:2d}: {ln}")

res = subprocess.run(
    ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", out_cpp, "-o", out_exe],
    capture_output=True, text=True,
)
print(f"Compile exit={res.returncode} stderr='{res.stderr.strip()}'")
sys.exit(res.returncode)
