"""Verify the hyperlinks and image sources in a generated standalone report."""
from html.parser import HTMLParser
from pathlib import Path
import sys
from urllib.parse import unquote, urlsplit


class Destinations(HTMLParser):
    def __init__(self):
        super().__init__()
        self.paths = set()

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key in {"href", "src"} and value:
                url = urlsplit(value)
                if not url.scheme and not url.netloc and url.path:
                    self.paths.add(unquote(url.path))


def check_report(directory):
    if not (directory / "index.html").is_file():
        raise ValueError(f"Missing report index in {directory}")
    seen, missing = 0, []
    for page in sorted(directory.rglob("*.html")):
        doc = Destinations()
        doc.feed(page.read_text(encoding="utf-8"))
        seen += len(doc.paths)
        for dest in sorted(doc.paths):
            if not (page.parent / dest).exists():
                missing.append(f"{page.relative_to(directory)} -> {dest}")
    if missing:
        raise ValueError("Missing report destinations:\n" + "\n".join(missing))
    print(f"Verified {seen} local report destinations.")


if __name__ == "__main__":
    check_report(Path(sys.argv[1]))
