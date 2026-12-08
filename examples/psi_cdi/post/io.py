"""Readers for Neko outputs and Saini's Nek5000 dumps.

`load_run` refuses an output directory without a MANIFEST (`post.manifest`). Outputs from before the
manifest (the old branch's references) are read with `legacy=True`; the gate traces those by hand.
"""
import glob
import os

import numpy as np
from mpi4py import MPI
from pysemtools.datatypes.coef import Coef
from pysemtools.datatypes.field import Field
from pysemtools.datatypes.msh import Mesh
from pysemtools.io.ppymech.neksuite import preadnek

from . import manifest

COMM = MPI.COMM_WORLD


class Run:
    """The frames of one output directory, on the mesh of its first frame.

    `thickness` is the z extent the area integrals divide by: one element thick in z for Neko's quasi-2D slabs,
    1 for Saini's 2D dumps (B is already an area weight there).
    """

    def __init__(self, files, meshfile, flip=False):
        if not files:
            raise FileNotFoundError("no frames")
        self.files = files
        self.msh = Mesh(COMM, data=preadnek(meshfile, COMM))
        self.coef = Coef(self.msh, COMM)
        self.N = self.msh.lx - 1
        self.flip = flip
        z = self.msh.z
        self.thickness = float(z.max() - z.min()) if self.msh.gdim == 3 else 1.0

    def frame(self, i):
        """(t, temp, scal0) of frame `i`. With `flip`, Saini's CLS and TLS are mapped to ours."""
        f = Field(COMM, data=preadnek(self.files[i], COMM))
        temp = f.fields["temp"][0] if f.fields["temp"] else None
        scal = f.fields["scal"][0] if f.fields["scal"] else None
        if self.flip:
            temp = None if temp is None else 1.0 - temp
            scal = None if scal is None else -scal
        return f.t, temp, scal


def load_run(outdir, legacy=False, prefix="field0"):
    """A Neko output directory. Without `legacy` it must hold a MANIFEST."""
    if not legacy:
        manifest.read(outdir)
    files = sorted(glob.glob(os.path.join(outdir, prefix + ".f?????")))
    return Run(files, files[0] if files else None)


def load_saini(rundir, prefix="cv0"):
    """Saini's Nek5000 dumps: 2D, his CLS = 1 - our phi, his TLS = - our psi. Nek writes the mesh only into the
    first `cv0` file."""
    files = sorted(glob.glob(os.path.join(rundir, prefix + ".f?????")))
    mesh = sorted(glob.glob(os.path.join(rundir, "cv0.f?????")))
    return Run(files, mesh[0] if mesh else None, flip=True)
