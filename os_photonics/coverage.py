"""Query the PLAN table shipped with this installation."""
from importlib import resources


def search(query=""):
    text = resources.files("os_photonics.guides").joinpath("coverage.md").read_text(encoding="utf8")
    rows = [line.strip("|").split("|") for line in text.splitlines() if line.startswith("|")]
    fields = ("area", "state", "entry", "check", "limits")
    return [dict(zip(fields, map(str.strip, row))) for row in rows[2:]
            if query.casefold() in " ".join(row).casefold()]
