"""The MANIFEST each `run.sh` writes into an output directory, and its check.

A MANIFEST is `key = value` lines: branch commit and dirty flag, Neko commit (from the log), binary sha256,
`.case` sha256, `.f90` sha256s, device and host. `post.io.load_run` refuses an output directory without one.
"""
import os

NAME = "MANIFEST"
REQUIRED = ("branch_commit", "neko_commit", "binary_sha256", "case_sha256", "f90_sha256", "device", "host")


def read(outdir):
    """The manifest of `outdir` as a dict. Raises FileNotFoundError if there is none, ValueError if a key is missing."""
    fn = os.path.join(outdir, NAME)
    if not os.path.isfile(fn):
        raise FileNotFoundError(f"{outdir}: no {NAME}; post/ scores only manifested outputs")
    out = {}
    for line in open(fn):
        if "=" in line and not line.lstrip().startswith("#"):
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    missing = [k for k in REQUIRED if k not in out]
    if missing:
        raise ValueError(f"{fn}: missing {', '.join(missing)}")
    return out
