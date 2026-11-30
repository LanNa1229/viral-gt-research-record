"""New archive launcher. It executes the historical renderer without changing its bytes."""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

def main():
    here = Path(__file__).resolve().parent
    fig = here / "07_figure_rendering"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory to receive the regenerated artwork")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.exists():
        parser.error("Choose a new output directory")
    with tempfile.TemporaryDirectory(prefix="figure7d-") as temp:
        replay = Path(temp) / "analysis" / "figure"
        for sub in ("scripts", "results", "qc"):
            (replay / sub).mkdir(parents=True)
        for name in ("render.py", "common.py", "Figure3D_gene_annotation_evidence.tsv", "Figure3D_homology_ribbons.tsv"):
            sources = list(fig.rglob(name))
            if len(sources) != 1:
                raise RuntimeError(f"Expected one archived {name}, found {len(sources)}")
            dest = replay / ("scripts" if name.endswith(".py") else "") / name
            source = sources[0]
            if os.name == "nt" and str(source).startswith(chr(92) * 2):
                source = chr(92) * 2 + "?" + chr(92) + "UNC" + chr(92) + str(source)[2:]
            shutil.copyfile(source, dest)
        env = os.environ.copy()
        env["SOURCE_DATE_EPOCH"] = "1793250000"
        env["PYTHONUTF8"] = "1"
        subprocess.run([sys.executable, "-B", str(replay / "scripts/render.py")],
                       cwd=replay, env=env, check=True)
        art = list(replay.glob("Figure3D_Cluster7_*"))
        if len(art) != 12:
            raise RuntimeError(f"Expected 12 artwork files, found {len(art)}")
        output.mkdir()
        for path in art:
            shutil.copyfile(path, output / path.name)

if __name__ == "__main__":
    main()
