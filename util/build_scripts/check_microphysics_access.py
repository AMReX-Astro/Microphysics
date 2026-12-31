"""Catch bare getters before a C++ condition silently tests a function pointer."""

import re
import sys
from pathlib import Path

NON_CODE = re.compile(
    r'//[^\n]*|/\*.*?\*/|R"([^\s()\\]{0,16})\(.*?\)\1"'
    r'|"(?:\\.|[^"\\])*"|(?<!\w)\'(?:\\.|[^\'\\\n])*\'',
    re.DOTALL,
)

# These namespaces are reserved for generated parameters and EOS limits.
ACCESS = re.compile(
    r"\b(?:(\w+_rp)\s*::\s*(?!set_)(\w+)|"
    r"(EOSData)\s*::\s*((?:min|max)\w+))\b(?!\s*(?:\(|::))"
)


def check_file(path):
    text = path.read_text(encoding="utf-8")
    if "_rp" not in text and "EOSData" not in text:
        return True
    code = NON_CODE.sub(lambda m: " " + "\n" * m[0].count("\n"), text)
    valid = True
    for match in ACCESS.finditer(code):
        if re.search(r"\busing\s+$", code[:match.start()]):
            continue
        group, field = (match[1] or match[3], match[2] or match[4])
        line = code.count("\n", 0, match.start()) + 1
        print(f"{path}:{line}: error: use {group}::{field}() to read or "
              f"{group}::set_{field}(value) to write this parameter.", file=sys.stderr)
        valid = False
    return valid


if __name__ == "__main__":
    sys.exit(int(not all(check_file(Path(arg)) for arg in sys.argv[1:])))
