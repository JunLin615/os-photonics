"""Query the PLAN table shipped with this installation."""
from importlib import resources


def search(query=""):
    text = resources.files("os_photonics.guides").joinpath("coverage.md").read_text(encoding="utf8")
    rows = [line.strip("|").split("|") for line in text.splitlines() if line.startswith("|")]
    fields = ("area", "state", "entry", "check", "limits")
    return [dict(zip(fields, map(str.strip, row))) for row in rows[2:]
            if query.casefold() in " ".join(row).casefold()]


def manual(name=None, *, query=""):
    """List bundled Markdown, search by line, or read one exact bundled file."""
    root = resources.files("os_photonics.guides")
    pages = {p.name:p for p in root.iterdir() if p.name.endswith(".md") and p.is_file()}
    if name is not None:
        if name not in pages or query:
            raise ValueError("give one installed Markdown filename without a query")
        return pages[name].read_text(encoding="utf8")
    if not query:
        return sorted(pages)
    needle = query.casefold()
    matches = []
    for filename,page in sorted(pages.items()):
        count = 0
        for line,text in enumerate(page.read_text(encoding="utf8").splitlines(),1):
            pos = text.casefold().find(needle)
            if pos>=0:
                if count==0:
                    matches.append(dict(filename=filename,line=line,
                                        excerpt=text[max(0,pos-80):pos+len(query)+80]))
                count += 1
        if count:
            matches[-1]["matching_lines"] = count
    return matches
