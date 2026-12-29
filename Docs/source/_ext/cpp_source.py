"""Sphinx role for linking C++ headers and declarations to GitHub.

A bare identifier searches for a class, struct, or enum declaration in interfaces/*.H.
    :cpp-source:`eos_t`

A bare header name links to interfaces/. Use a repository-relative path
for headers elsewhere. Generated headers link to their template or generator.
    :cpp-source:`eos_type.H`
    :cpp-source:`linpack.H <util/linpack.H>`

A function target must include the header name, a colon, and the function
name followed by empty parentheses. Use the explicit title syntax to choose
what readers see in the link.
    :cpp-source:`burn_to_eos <burn_type.H:burn_to_eos()>`

The build links to the header or declaration in the committed revision.
"""

import re
import subprocess
from pathlib import Path

from docutils import nodes
from sphinx.util.docutils import SphinxRole
from sphinx.util.nodes import split_explicit_title


GENERATED_HEADERS = {
    "network_properties.H": "networks/general_null/network_header.template",
    "extern_parameters.H": "util/build_scripts/write_probin.py",
    "extern_type.H": "util/build_scripts/write_probin.py",
    "extern_job_info_tests.H": "util/build_scripts/write_probin.py",
}


def git_source(*args, **kwargs):
    # Locate the checkout from docs/source/_ext regardless of the build directory.
    repo = Path(__file__).resolve().parents[3]
    return subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, text=True, **kwargs
    )


class CppSourceRole(SphinxRole):
    """Link a header or a declaration within it at the documented commit."""

    def run(self):
        _, title, target = split_explicit_title(self.text)
        label = nodes.literal(self.rawtext, title)
        try:
            url = self.source_url(target)
        except (OSError, subprocess.CalledProcessError, ValueError) as exc:
            # Keep the label visible and report the problem at its use site.
            message = self.inliner.reporter.warning(
                f"cpp-source: {exc}", line=self.lineno
            )
            return [label], [message]

        link = nodes.reference(self.rawtext, refuri=url)
        link += label
        return [link], []

    def source_url(self, target):
        commit = self.config.cpp_source_commit
        if not commit:
            raise ValueError("a Git checkout is required to resolve source links")

        header, separator, function = target.partition(":")
        if re.fullmatch(r"(?:[\w-]+/)*[\w-]+\.H", header):
            location = self.header_location(commit, header, function if separator else None)
        elif re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", target):
            location = self.type_location(commit, target)
        else:
            raise ValueError(f"expected a type, header, or Header.H:function() target, got {target!r}")

        repository = "https://github.com/AMReX-Astro/Microphysics"
        return f"{repository}/blob/{commit}/{location}"

    def header_location(self, commit, header, function):
        path = header if "/" in header else f"interfaces/{header}"
        if function is None:
            path = GENERATED_HEADERS.get(header, path)
            if git_source("cat-file", "-e", f"{commit}:{path}").returncode:
                raise ValueError(f"no source found at {path}")
            return path
        source = git_source("cat-file", "blob", f"{commit}:{path}")
        if source.returncode:
            raise ValueError(f"no header found at {path}")

        name = re.fullmatch(r"([A-Za-z_][A-Za-z_0-9]*)\(\)", function)
        if not name:
            raise ValueError(f"expected a function name followed by (), got {function!r}")

        # Match return types and specifiers used in these headers. Skip statements
        # like `return pow(...)` that would otherwise resemble a declaration.
        declaration = re.compile(
            rf"^[ \t]*(?!(?:return|co_return|throw|new)\b)"
            rf"(?:[A-Za-z_][\w:<>,*&]*[ \t]+)+{name[1]}[ \t]*\(",
            re.MULTILINE,
        )
        # The first declaration is the link target when build branches repeat it.
        match = declaration.search(source.stdout)
        if not match:
            raise ValueError(f"no declaration found for {function!r} in {path}")
        line = source.stdout.count("\n", 0, match.start()) + 1
        return f"{path}#L{line}"

    def type_location(self, commit, name):
        # Match the complete type name at the start of a declaration.
        declaration = rf"^[[:space:]]*(class|struct|enum)[[:space:]]+{name}([[:space:]:{{<;]|$)"
        # Search the same commit used in the GitHub URL so the line number agrees.
        matches = git_source(
            "grep", "-n", "-z", "--no-color", "--no-column", "-E",
            "-e", declaration, commit, "--", "interfaces/*.H"
        )
        # Git grep uses status 1 for no matches and reports other failures separately.
        if matches.returncode == 1:
            raise ValueError(f"no declaration found for {name!r} in interfaces/*.H")
        matches.check_returncode()

        lines = matches.stdout.splitlines()
        if len(lines) != 1:
            raise ValueError(f"multiple declarations found for {name!r} in interfaces/*.H")

        # With -n -z, each match has NUL-separated fields for commit:path,
        # line number, and the matching line's text.
        location, line, _ = lines[0].split("\0", 2)
        path = location.removeprefix(f"{commit}:")
        return f"{path}#L{line}"


def setup(app):
    try:
        commit = git_source("rev-parse", "--verify", "HEAD", check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        commit = ""
    # An env setting tells Sphinx to reread documents when the commit changes.
    app.add_config_value("cpp_source_commit", commit, "env")
    app.add_role("cpp-source", CppSourceRole())
