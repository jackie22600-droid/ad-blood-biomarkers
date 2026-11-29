"""Fill manuscript placeholders with result tables and build DOCX/PDF."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

PANDOC = Path(r"C:\Users\ACER\AppData\Local\Pandoc\pandoc.exe")
EDGE = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
MANUSCRIPT = PROJECT_ROOT / "manuscript"
TABLES = PROJECT_ROOT / "results" / "tables"


def main() -> None:
    source = (MANUSCRIPT / "main.md").read_text(encoding="utf-8")
    replacements = {
        "{{TABLE1}}": TABLES / "table1_cohorts.md",
        "{{TABLE2}}": TABLES / "table2_dea.md",
        "{{TABLE3}}": TABLES / "table3_candidates.md",
        "{{TABLE4}}": TABLES / "table4_enrichment.md",
        "{{TABLE5}}": TABLES / "table5_ml.md",
    }
    for placeholder, path in replacements.items():
        if placeholder in source:
            source = source.replace(placeholder, path.read_text(encoding="utf-8"))

    filled = MANUSCRIPT / "main_filled.md"
    filled.write_text(source, encoding="utf-8")
    print(f"Wrote {filled}")

    docx = MANUSCRIPT / "main.docx"
    subprocess.run(
        [str(PANDOC), filled.name, "-o", docx.name, "--resource-path=.:.."],
        cwd=MANUSCRIPT,
        check=True,
    )
    print(f"Wrote {docx}")

    html = MANUSCRIPT / "main.html"
    subprocess.run(
        [
            str(PANDOC),
            filled.name,
            "-o",
            html.name,
            "--standalone",
            "--embed-resources",
            "--css",
            "manuscript.css",
            "--metadata",
            "pagetitle=Blood transcriptomic signatures of Alzheimer's disease and mild cognitive impairment",
            "--resource-path=.:..",
        ],
        cwd=MANUSCRIPT,
        check=True,
    )
    print(f"Wrote {html}")

    pdf = MANUSCRIPT / "main.pdf"
    profile = MANUSCRIPT / ".edge-profile"
    subprocess.run(
        [
            str(EDGE),
            "--headless",
            "--disable-gpu",
            "--no-sandbox",
            f"--user-data-dir={profile}",
            "--no-pdf-header-footer",
            "--run-all-compositor-stages-before-draw",
            "--virtual-time-budget=10000",
            f"--print-to-pdf={pdf}",
            html.resolve().as_uri(),
        ],
        check=True,
    )
    print(f"Wrote {pdf}")


if __name__ == "__main__":
    main()
