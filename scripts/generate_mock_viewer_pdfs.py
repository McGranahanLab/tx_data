"""Write tiny placeholder PDFs where the TX viewer's PDFs live on Nemo (tx_viewer_static, 2026-12-03).

WES (tx842_release mock): per CONIPHER tumour folder, the mutation copy number plot and tree plot, plus one ASCAT
all-solutions PDF per sample of the tumour's cp_table.csv. WGS (conipher_wgs_pdfs mock): the two CONIPHER plots
per tumour of the WGS cohort manifest. Deliberate gaps so the `missing` issues are exercised: the last WES tumour
folder gets no tree plot (nor does any tumour without a mutation_trees folder), and the first WES tumour's last sample no ASCAT PDF. Deterministic.

  python scripts/generate_mock_viewer_pdfs.py
"""

from __future__ import annotations

import csv
import json

from tx_data.paths import DEFAULT_MOCK_ROOT
from tx_data.sources import alt_root


def mock_pdf(title: str) -> bytes:
    """A valid one-page PDF showing `title` (ASCII only)."""
    text = title.replace("\\", "").replace("(", "").replace(")", "")
    stream = f"BT /F1 12 Tf 40 760 Td (MOCK {text}) Tj ET".encode()
    objs = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595 842] /Contents 4 0 R "
        b"/Resources << /Font << /F1 5 0 R >> >> >>",
        b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"\nendstream",
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    ]
    out, offsets = bytearray(b"%PDF-1.4\n"), []
    for i, body in enumerate(objs, 1):
        offsets.append(len(out))
        out += f"{i} 0 obj\n".encode() + body + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode()
    out += b"".join(f"{o:010d} 00000 n \n".encode() for o in offsets)
    out += f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    return bytes(out)


def _write(path, title: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(mock_pdf(title))


def main() -> None:
    release = alt_root("tx842_release", DEFAULT_MOCK_ROOT)
    alpaca_in = alt_root("alpaca_wes_input", DEFAULT_MOCK_ROOT)
    tumour_dirs = sorted(release.glob("*/mutation_clusters/tumour_*"))
    n = 0
    for i, tdir in enumerate(tumour_dirs):
        patient, num = tdir.parent.parent.name, tdir.name.removeprefix("tumour_")
        tid = f"{patient}-Tumour{num}"
        _write(tdir / f"{patient}_{num}_pyclone_cluster_assignment_copynumber_clean.pdf", f"mutation copynumber {tid}")
        trees = release / patient / "mutation_trees" / f"tumour_{num}"
        if trees.is_dir() and i != len(tumour_dirs) - 1:   # never create CONIPHER folders the mock doesn't have
            _write(trees / "pytree_and_bar.pdf", f"tree plot {tid}")
        cp = alpaca_in / tid / "cp_table.csv"
        if cp.is_file():
            with open(cp) as fh:
                samples = next(csv.reader(fh))[:-1]
            if i == 0:
                samples = samples[:-1]
            for s in samples:
                _write(release / patient / "ascat" / "combined_qc" / s / f"{s}.subclonal.mutcpn.AllSolutions.pdf",
                       f"ASCAT solutions {s}")
        n += 1
    wgs_root = alt_root("conipher_wgs_pdfs", DEFAULT_MOCK_ROOT)
    manifest = json.loads((DEFAULT_MOCK_ROOT / "_cohort_manifest_wgs.json").read_text())
    for t in manifest["tumours"]:
        tid = t["tumour_id_canonical"]
        _write(wgs_root / tid / f"{tid}_pyclone_cluster_assignment_copynumber_clean.pdf", f"WGS mutation copynumber {tid}")
        _write(wgs_root / tid / "pytree_and_bar.pdf", f"WGS tree plot {tid}")
    print(f"wrote mock viewer PDFs for {n} WES and {len(manifest['tumours'])} WGS tumours")


if __name__ == "__main__":
    main()
