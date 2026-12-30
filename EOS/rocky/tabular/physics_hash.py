"""Generate the physics ID used by the rocky executable and its tables."""

from hashlib import sha256
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]


def physics_id():
    sources = [*root.glob("analytic/*.H"), root / "free_energy.H",
               root / "tabular/free_energy_table.H", root / "tabular/hybrid.H"]
    digest = sha256()
    for path in sorted(sources):
        digest.update(path.relative_to(root).as_posix().encode() + b"\0")
        digest.update(path.read_text(encoding="utf-8").encode() + b"\0")
    return digest.hexdigest()


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(physics_id())
    else:
        target = Path(sys.argv[1])
        text = f'namespace rocky {{ inline constexpr char physics_id[] = "{physics_id()}"; }}\n'
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
