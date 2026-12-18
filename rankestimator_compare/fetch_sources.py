"""Fetch only the three pinned upstream source files used by the MATLAB/R runner."""
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent / "vendor"
HDTSA = ("cran/HDTSA", "c2a0acf061a398a94365b93470ca1ce530f27d50")
CP = ("JinyuanChang-Lab/CPTensorTimeSeries", "82890dc4bf8802cc7a8dcdac409107b6149eaa08")
FILES = [
    (CP, "Simulation/cp_cciso.R", "9ae0f468b1f5c758ab709d9b07fae583ad4732124ad5cb71c511255249f24b07"),
    (HDTSA, "R/CP_functions_unified.R", "b3f3fc6e51093c90defc4e200565eda9c889896efc728fb413e80a366669b97c"),
    (HDTSA, "src/PCAtools.cpp", "8eac318490f1d41af5de2b5ee7119f2a4811bb3068b190faa782fd5a23c3b77c"),
]


def main():
    for (project, commit), path, digest in FILES:
        dest = ROOT / f"{project.split('/')[-1]}-{commit}" / path
        if dest.exists():
            data = dest.read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/{project}/{commit}/{path}"
            with urlopen(url, timeout=60) as response:
                data = response.read()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {dest}. Check the source before retrying.")
        if not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(dir=dest.parent, delete=False) as tmp:
                tmp.write(data)
            Path(tmp.name).replace(dest)
        print(f"Verified {project}@{commit} {path}")


if __name__ == "__main__":
    main()
