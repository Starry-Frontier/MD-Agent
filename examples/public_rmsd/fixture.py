"""Generate a synthetic C-alpha geometry test with an analytical RMSD.

The residue and atom names enable GROMACS group selection. The points are
pure geometry and the minimal topology is for analysis only.
"""

from pathlib import Path
from typing import Callable


# Each vector has length 5. Their centroid is at the origin.
DIRECTIONS = tuple(
    vector
    for a in (-3, 3)
    for b in (-4, 4)
    for vector in ((a, b, 0), (0, a, b), (b, 0, a))
)


def _gro(frame: int) -> str:
    """Write positions on the 0.001 nm XTC grid, using integer picometres."""
    lines = [f"Synthetic CA cloud t= {10 * frame:.3f}", str(len(DIRECTIONS))]
    scale = 80 + 2 * frame
    for i, (x, y, z) in enumerate(DIRECTIONS, 1):
        for _ in range(frame % 4):
            x, y = -y, x
        xyz = (2000 + 15 * frame + scale * x,
               2000 - 12 * frame + scale * y,
               2000 + 7 * frame + scale * z)
        lines.append(f"{i:5d}{'ALA':<5}{'CA':>5}{i:5d}" +
                     "".join(f"{v / 1000:8.3f}" for v in xyz))
    lines.append("   4.00000   4.00000   4.00000")
    return "\n".join(lines) + "\n"


def generate(directory: Path, run_gmx: Callable) -> dict:
    """Create reference.tpr and trajectory.xtc in an empty GROMACS workdir."""
    topology = """[ defaults ]
1 2 no 1.0 1.0
[ atomtypes ]
X 12.0 0.0 A 0.0 0.0
[ moleculetype ]
Cloud 0
[ atoms ]
"""
    topology += "".join(f"{i} X {i} ALA CA {i} 0.0 12.0\n"
                        for i in range(1, len(DIRECTIONS) + 1))
    topology += "[ system ]\nSynthetic CA cloud\n[ molecules ]\nCloud 1\n"
    parameters = """integrator = md
nsteps = 0
ld-seed = 42
continuation = yes
cutoff-scheme = Verlet
coulombtype = Cut-off
rcoulomb = 1.0
rvdw = 1.0
"""
    frames = range(11)
    (directory / "cloud.top").write_text(topology, encoding="ascii")
    (directory / "cloud.mdp").write_text(parameters, encoding="ascii")
    (directory / "reference.gro").write_text(_gro(0), encoding="ascii")
    (directory / "frames.gro").write_text("".join(map(_gro, frames)), encoding="ascii")
    run_gmx("grompp", "-f", "cloud.mdp", "-p", "cloud.top",
            "-c", "reference.gro", "-o", "reference.tpr")
    run_gmx("trjconv", "-s", "reference.tpr", "-f", "frames.gro",
            "-o", "trajectory.xtc", selections="System\n")

    # The optimal rigid fit undoes the rotation and translation. All points
    # move radially by exactly 5 * 2 pm per frame, so RMSD = 0.010 * frame nm.
    return {"atoms": len(DIRECTIONS), "expected_nm": [i / 100 for i in frames]}
