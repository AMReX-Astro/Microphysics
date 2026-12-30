"""Exercise table publication, reuse, validation and the analytic bypass."""

from pathlib import Path
import subprocess
import tempfile


here = Path(__file__).resolve().parent
source = here.parents[1] / "EOS/rocky/tabular/rocky_tables.dat"


def run(path, *options, error=None):
    result = subprocess.run([here / "main3d.gnu.ex", here / "inputs",
                             f"eos.rocky_table_file={path}", *options],
                            cwd=path.parent, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, check=False)
    if error is None:
        result.check_returncode()
    elif result.returncode == 0 or error not in result.stdout:
        raise RuntimeError(result.stdout)


with tempfile.TemporaryDirectory() as tmp:
    table = Path(tmp) / "test.dat"
    run(table, "eos.rocky_use_tables=0")
    assert not table.exists()
    run(table)
    generated = table.read_bytes()
    assert generated[:72] == source.read_bytes()[:72]
    stamp = table.stat().st_mtime_ns
    run(table)
    assert stamp == table.stat().st_mtime_ns
    for offset, message in [(8, "stale rocky table"), (80, "checksum mismatch"),
                            (0, "wrong rocky table version")]:
        damaged = bytearray(generated)
        damaged[offset] ^= 1
        table.write_bytes(damaged)
        run(table, error=message)
        assert table.read_bytes() == damaged
    table.write_bytes(generated[:-1])
    run(table, error="wrong rocky table length")
    run(table, "eos.rocky_use_tables=0")
    assert table.read_bytes() == generated[:-1]
