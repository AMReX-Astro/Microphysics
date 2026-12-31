"""Check C++ overload resolution independently of the source scanner."""

import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]


class ParameterAccessTest(unittest.TestCase):
    def test_accessor_conversions(self):
        """Exercise the generated API and EOS limits with minimal AMReX declarations."""
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            params = root / "_parameters"
            params.write_text("""@namespace: network
use_tables bool 0
small_x real 1.e-30
name string ""
""")
            subprocess.run([sys.executable, ROOT / "util/build_scripts/write_probin.py",
                            "--pa", params, "--cxx_prefix", root / "extern"], check=True)
            (root / "AMReX_BLFort.H").touch()
            (root / "AMReX_REAL.H").write_text("""
#pragma once
#include <string>
namespace amrex {
    using Real = double;
    namespace literals {
        constexpr Real operator""_rt(long double x) { return x; }
    }
}
""")
            (root / "AMReX_Gpu.H").write_text("""
#define AMREX_GPU_HOST_DEVICE
#define AMREX_FORCE_INLINE inline
#define EXPAND_HOST_CODE(...) __VA_ARGS__
#define AMREX_IF_ON_HOST(x) EXPAND_HOST_CODE x
#define AMREX_IF_ON_DEVICE(x)
""")
            compiler = shlex.split(os.environ.get("CXX", "c++"))

            def compile_body(body):
                source = """
#include <extern_parameters.H>
#include <eos_data.H>
using network_rp::use_tables;
using network_rp::set_use_tables;
namespace params = network_rp;
#define PARAM(name) network_rp::name
void consume(bool);
void test() {
""" + body + "\n}"
                return subprocess.run([*compiler, "-std=c++20", "-fsyntax-only",
                                       "-I", root, "-I", ROOT / "interfaces", "-x", "c++", "-"],
                                      input=source, capture_output=True, text=True, check=False)

            result = compile_body("""
if (use_tables()) {}
consume(params::use_tables());
set_use_tables(use_tables());
params::set_small_x(PARAM(small_x)());
PARAM(set_name)(params::name());
EOSData::set_mintemp(EOSData::mintemp());
""")
            self.assertEqual(result.returncode, 0, result.stderr)
            for body in ("if (use_tables) {}",
                         "consume(params::use_tables);",
                         "auto floor = PARAM(small_x);",
                         "using namespace network_rp; if (name) {}",
                         "auto ptr = &use_tables;",
                         "if (set_use_tables) {}",
                         "set_use_tables(params::set_small_x);",
                         "auto setter = PARAM(set_name);",
                         "using EOSData::mintemp; if (mintemp) {}",
                         "consume(EOSData::set_mintemp);"):
                with self.subTest(body=body):
                    self.assertNotEqual(compile_body(body).returncode, 0)


if __name__ == "__main__":
    unittest.main()
